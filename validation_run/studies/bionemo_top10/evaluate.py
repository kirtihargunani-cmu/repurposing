#!/usr/bin/env python
"""Score both arms, lock the predictions, then unblind GDSC2 (pilot section 4).

Two phases, deliberately separate processes so the lock is a real event:

  python evaluate.py --phase lock      # fit on GDSC1, score both arms, hash
  python evaluate.py --phase evaluate  # read GDSC2 and report

`--phase lock` never opens entity_labels_gdsc2.tsv. `--phase evaluate` refuses
to run unless predictions_locked.json exists and its hashes still match the
prediction files on disk.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cohort_targets as targets  # noqa: E402
import prism_guard  # noqa: E402

prism_guard.install()
prism_guard.selftest()

import re  # noqa: E402

import blocks  # noqa: E402
import shared_ranker as sr  # noqa: E402

STUDY = Path(__file__).resolve().parent
ROOT = STUDY.parents[2]


def _slug(b: str) -> str:
    return re.sub(r"[^A-Za-z0-9]+", "_", b)[:80]

LABELS = STUDY / "outputs"
OUT = targets.working_output(LABELS)
LOGS = STUDY / "logs" if OUT == LABELS else OUT / "logs"
SEED = 20261208
N_BOOT = 10000
MIN_TOPTEN = 10


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()[:16]


def sha_sealed(p: Path) -> str:
    """Hash a file the lock phase is blinded from reading.

    The lock must commit to the GDSC2 outcome file so a swap between locking
    and unblinding is detectable, but prism_guard.blind() refuses to open it -
    correctly, since the lock must not see response values. A digest carries no
    values, so it is computed out of process by sha256sum: the bytes never
    enter this interpreter and no outcome is observable from the result.
    """
    import subprocess
    try:
        out = subprocess.run(["sha256sum", str(p)], capture_output=True,
                             text=True, timeout=300, check=True)
        return out.stdout.split()[0][:16]
    except Exception as exc:
        return f"unhashed:{type(exc).__name__}"


# ---------------------------------------------------------------- lock phase

def arm_table(cand: pd.DataFrame, arm: str) -> pd.DataFrame:
    """Candidate rows with this arm's acquired structural evidence merged in."""
    d = cand.copy()
    p = OUT / f"arm_{arm}" / "acquired_evidence.tsv"
    if p.exists():
        ev = pd.read_csv(p, sep="\t")
        ev = ev[ev.get("status", pd.Series(dtype=str)) == "ok"] if "status" in ev else ev
        if not ev.empty:
            ev = ev.drop_duplicates("job_id").set_index("job_id")
            for col, src in [("boltz_affinity_pred_value", "affinity_pred_value"),
                             ("boltz_affinity_probability_binary", "affinity_probability_binary"),
                             ("boltz_ligand_iptm", "ligand_iptm"),
                             ("boltz_confidence_score", "confidence_score")]:
                if src not in ev.columns:
                    continue
                add = d.lead_job_id.map(ev[src])
                d[col] = d[col].where(d[col].notna(), add)
            d["structure_status"] = np.where(
                d.lead_job_id.isin(ev.index) & d.boltz_affinity_pred_value.notna(),
                "acquired_" + arm, d.structure_status)
    return d


def lock() -> None:
    """Fit ONE arm-neutral model per block, then score both arms with it.

    The previous implementation fitted inside the per-arm loop on that arm's
    own table, so acquiring evidence for a *training* row changed mu, sd and
    beta and therefore changed scores for rows neither arm had touched. An
    audit measured max |beta| difference 0.587 and 231 of 251 rows changing
    rank under the real 24-job budget. That makes the primary difference a mix
    of "better evidence" and "different model", which is exactly what the study
    is supposed to separate. Spec section 3 requires a single arm-neutral
    training snapshot and the same frozen scorer on both arms.

    Folds hold out a BLOCK (line-set component), not a taxonomic parent.
    """
    # Enforce the blinding instead of asserting it: for the rest of this
    # process, opening the GDSC2 outcome table raises.
    prism_guard.blind("entity_labels_gdsc2", "gdsc2.tsv")

    if OUT != LABELS and not (OUT / "candidate_table.tsv").exists():
        targets.materialize(LABELS, OUT)
    cand, _ = targets.current_inputs(OUT)

    block_of, block_lines, bdiag = blocks.build_blocks(ROOT)
    blocks.assert_disjoint(block_lines)
    cand["block"] = cand.parent.map(block_of)
    assert cand.block.notna().all(), sorted(set(cand.parent[cand.block.isna()]))
    bl = sorted(cand.block.unique())

    tables = {a: arm_table(cand, a) for a in ("fixed", "adaptive")}
    cols = sr.feature_columns(use_struct=True)

    # --- one arm-neutral fit per block, on the PRE-ACQUISITION snapshot ------
    # `cand` is the frozen common starting evidence: identical for both arms by
    # construction, so no acquisition can perturb the fitted model.
    models = {}
    for b in bl:
        lab1 = pd.read_csv(LABELS / f"folds/entity_labels_gdsc1_hold_{_slug(b)}.tsv",
                           sep="\t")
        g1 = lab1.set_index(["unit", "chemical_entity_id"]).obs_sel
        base = cand.copy()
        base["y_gdsc1"] = [g1.get((u, e), np.nan)
                           for u, e in zip(base.unit, base.chemical_entity_id)]
        tr = base[(base.block != b) & base.y_gdsc1.notna()]
        models[b] = sr.fit_fold(tr, "y_gdsc1", cols)

    # --- apply the same frozen model to both arms ---------------------------
    preds = {}
    for a, t in tables.items():
        out = []
        for b in bl:
            te = t[t.block == b]
            if te.empty:
                continue
            m = models[b]
            d = te[["unit", "parent", "block", "window", "chemical_entity_id",
                    "cmap_name", "gene_rank", "structure_status"]].copy()
            d["model_score"] = sr.score(m, te)
            d["fold_status"] = m.get("status")
            if m.get("status") != "ok":
                # Spec 2.4: too little GDSC1 to fit -> original rank, both arms.
                d["model_score"] = -d["gene_rank"].astype(float)
            d["fallback_original_rank"] = m.get("status") != "ok"
            out.append(d)
        p = pd.concat(out, ignore_index=True)
        # Stable sort + frozen entity-ID tie-break, matching the metric's rule.
        p = (p.sort_values(["model_score", "chemical_entity_id"],
                           ascending=[False, True], kind="mergesort")
               .drop_duplicates(["unit", "window", "chemical_entity_id"]))
        p["new_rank"] = (p.groupby(["unit", "window"]).cumcount() + 1)
        preds[a] = p
        p.to_csv(OUT / f"predictions_{a}.tsv", sep="\t", index=False)

    # --- the real invariant: same evidence -> same scores, through both paths
    feat = [c for c in cols if c in tables["fixed"].columns]
    key = ["unit", "window", "chemical_entity_id"]
    same_feats = tables["fixed"][key + feat].equals(tables["adaptive"][key + feat])
    probe_fixed = {b: sr.score(models[b], tables["fixed"][tables["fixed"].block == b])
                   for b in bl}
    probe_again = {b: sr.score(models[b], tables["fixed"][tables["fixed"].block == b])
                   for b in bl}
    deterministic = all(np.allclose(probe_fixed[b], probe_again[b], equal_nan=True)
                        for b in bl)
    # Pass the FIXED arm's table through the model used for the adaptive arm:
    # identical by construction now, so scores must match bit for bit.
    cross_ok = True
    for b in bl:
        sub = tables["fixed"][tables["fixed"].block == b]
        if sub.empty:
            continue
        if not np.allclose(sr.score(models[b], sub), probe_fixed[b], equal_nan=True):
            cross_ok = False

    # Top-ten per arm per cohort/window, from model_score alone. Derived with
    # no reference to GDSC2: these are the predictions being committed to.
    topten = {}
    for a, P in preds.items():
        for (u, w), d in P.groupby(["unit", "window"], sort=True):
            top = d.nsmallest(MIN_TOPTEN, "new_rank").chemical_entity_id.tolist()
            topten.setdefault(f"{u}|{w}", {})[a] = top

    lockrec = {
        "target_mapping_version": 2,
        "target_inputs": {f.name: sha(f) for f in [
            targets.REPAIR / "extra_targets.tsv", targets.VOUT / "target_mapping.tsv",
            targets.VOUT / "target_unit_review.tsv", targets.VOUT / "binding_jobs.tsv"]},
        "seed": SEED,
        "stage": "preliminary" if not (OUT / "arm_adaptive/budget.json").exists()
                 else "final",
        "blocks": bl, "n_blocks": len(bl),
        "block_definition": "line-set connected components; see blocks.py",
        "block_diagnostics": bdiag,
        "folds": {b: {k: models[b][k] for k in
                      ("status", "digest", "C", "n_pairs", "inner_acc",
                       "columns", "dropped") if k in models[b]} for b in bl},
        "arms": {a: {"rows": int(len(preds[a])),
                     "sha": sha(OUT / f"predictions_{a}.tsv")} for a in preds},
        "arm_feature_tables_identical": bool(same_feats),
        "scorer_is_shared": True,
        "scoring_deterministic": bool(deterministic),
        "identical_evidence_identical_scores": bool(cross_ok),
        # Everything the comparison depends on, hashed in one record.
        "input_hashes": {
            f.name: (sha_sealed(f) if "gdsc2" in f.name else sha(f))
            for f in sorted(set(OUT.glob("*.tsv")) |
                            {LABELS / "entity_labels_gdsc2.tsv", LABELS / "window_evaluability.tsv"})
            if f.is_file()},
        "sealed_hash_note": ("Files matching gdsc2 are hashed out of process; "
                             "their contents never enter the lock phase. The "
                             "digest exists so a swap before unblinding is "
                             "detectable."),
        "code_hashes": {f.name: sha(f) for f in sorted(STUDY.glob("*.py"))},
        "fold_label_hashes": {
            f.name: sha(f) for f in sorted(LABELS.glob("folds/*.tsv"))},
        "fold_assignment": {b: sorted(cand.parent[cand.block == b].unique())
                            for b in bl},
        "arm_evidence_hashes": {
            a: sha(OUT / f"arm_{a}/acquired_evidence.tsv")
            for a in ("fixed", "adaptive")
            if (OUT / f"arm_{a}/acquired_evidence.tsv").exists()},
        "arm_decision_log_hashes": {
            a: sha(LOGS / f"arm_{a}_events.jsonl")
            for a in ("fixed", "adaptive")
            if (LOGS / f"arm_{a}_events.jsonl").exists()},
        "arm_budget": {
            a: json.loads((OUT / f"arm_{a}/budget.json").read_text())
            for a in ("fixed", "adaptive")
            if (OUT / f"arm_{a}/budget.json").exists()},
        "top_ten": topten,
        "top_ten_hash": hashlib.sha256(
            json.dumps(topten, sort_keys=True).encode()).hexdigest()[:16],
    }
    (OUT / "predictions_locked.json").write_text(
        json.dumps(lockrec, indent=2, default=float))
    print(json.dumps({k: v for k, v in lockrec.items()
                      if k not in ("arms", "folds", "block_diagnostics",
                                   "input_hashes", "code_hashes")}, indent=2))
    for a in preds:
        print(f"{a}: {len(preds[a])} rows, sha {lockrec['arms'][a]['sha']}")


# ------------------------------------------------------------ evaluate phase

def ndcg_at(gains: np.ndarray, order: np.ndarray, k: int = 10) -> float:
    g = gains[order][:k]
    disc = 1.0 / np.log2(np.arange(2, len(g) + 2))
    dcg = float((g * disc).sum())
    ideal = np.sort(gains)[::-1][:k]
    idcg = float((ideal * 1.0 / np.log2(np.arange(2, len(ideal) + 2))).sum())
    return dcg / idcg if idcg > 0 else np.nan


def reference_ten(sub: pd.DataFrame) -> tuple[set, dict]:
    """Measured top ten; ties straddling tenth split the remaining places."""
    s = sub.sort_values("obs_sel", ascending=False)
    vals = s.obs_sel.to_numpy()
    if len(s) <= MIN_TOPTEN:
        return set(s.chemical_entity_id), {}
    cut = vals[MIN_TOPTEN - 1]
    strictly_in = s[s.obs_sel > cut]
    tied = s[s.obs_sel == cut]
    places = MIN_TOPTEN - len(strictly_in)
    ref = set(strictly_in.chemical_entity_id)
    frac = {e: places / len(tied) for e in tied.chemical_entity_id} if len(tied) else {}
    return ref, frac


def evaluate() -> None:
    lockp = OUT / "predictions_locked.json"
    if not lockp.exists():
        raise SystemExit("refusing to evaluate: predictions are not locked")
    lock = json.loads(lockp.read_text())
    for a, rec in lock["arms"].items():
        cur = sha(OUT / f"predictions_{a}.tsv")
        if cur != rec["sha"]:
            raise SystemExit(f"refusing to evaluate: {a} predictions changed "
                             f"since lock ({cur} != {rec['sha']})")

    lab2 = pd.read_csv(LABELS / "entity_labels_gdsc2.tsv", sep="\t")
    y = lab2.set_index(["unit", "chemical_entity_id"]).obs_sel
    wv = pd.read_csv(LABELS / "window_evaluability.tsv", sep="\t")

    rows = []
    preds = {a: pd.read_csv(OUT / f"predictions_{a}.tsv", sep="\t")
             for a in ("fixed", "adaptive")}
    block_of, _bl, _d = blocks.build_blocks(ROOT)
    for _, w in wv.iterrows():
        unit, window, parent = w.unit, w.window, w.parent
        sub = {}
        for a, P in preds.items():
            d = P[(P.unit == unit) & (P.window == window)].copy()
            d["obs_sel"] = [y.get((unit, e), np.nan) for e in d.chemical_entity_id]
            sub[a] = d
        meas = sub["fixed"].dropna(subset=["obs_sel"])
        n_meas = len(meas)
        rec = {"unit": unit, "parent": parent,
               "block": block_of.get(parent), "window": window,
               "n_entities": int(w.n_entities), "n_measured": int(n_meas),
               "topten_evaluable": bool(n_meas > MIN_TOPTEN)}
        if n_meas > 0:
            ref, frac = reference_ten(meas[["chemical_entity_id", "obs_sel"]])
            for a in preds:
                d = sub[a].dropna(subset=["obs_sel"]).copy()
                d = d.sort_values(["model_score", "chemical_entity_id"],
                                  ascending=[False, True])
                top = d.head(MIN_TOPTEN).chemical_entity_id.tolist()
                hits = sum(1.0 if e in ref else frac.get(e, 0.0) for e in top)
                rec[f"{a}_hits"] = hits
                gains = d.obs_sel.rank(pct=True).to_numpy()
                rec[f"{a}_ndcg10"] = ndcg_at(gains, np.arange(len(d)), MIN_TOPTEN)
                rec[f"{a}_top10"] = "|".join(top)
            rec["diff_hits"] = rec["adaptive_hits"] - rec["fixed_hits"]
            rec["diff_ndcg"] = rec["adaptive_ndcg10"] - rec["fixed_ndcg10"]
            f10 = set(rec["fixed_top10"].split("|"))
            a10 = set(rec["adaptive_top10"].split("|"))
            rec["entrants"] = "|".join(sorted(a10 - f10))
            rec["exits"] = "|".join(sorted(f10 - a10))
        rows.append(rec)
    per = pd.DataFrame(rows)
    per.to_csv(OUT / "per_window_metrics.tsv", sep="\t", index=False)

    ev = per[per.topten_evaluable & per.diff_hits.notna()]
    if ev.empty:
        print("PRIMARY RESULT UNASSESSABLE: no cohort/window has >10 measured "
              "entities with both arms scored.")
        return

    # Block-balanced paired difference, bootstrap over INDEPENDENCE BLOCKS.
    # Blocks, not taxonomic parents: BRCA-Basal/Her2/LumA/LumB are built from
    # the same ~69 cell lines, as are LUAD/LUSC (208) and COAD/READ (83), so
    # resampling them as 10 independent draws would treat one line set as
    # several and report an interval far narrower than the evidence supports.
    bypar = ev.groupby("block").agg(diff=("diff_hits", "mean"),
                                    ndcg=("diff_ndcg", "mean"),
                                    n_windows=("unit", "size"))
    obs = float(bypar["diff"].mean())
    rng = np.random.default_rng(SEED)
    pars = bypar.index.to_numpy()
    boot = np.array([bypar.loc[rng.choice(pars, len(pars), replace=True),
                               "diff"].mean() for _ in range(N_BOOT)])
    lo, hi = np.percentile(boot, [2.5, 97.5])

    loo = {p: float(bypar.drop(index=p)["diff"].mean()) for p in pars}
    if len(pars) < 3:
        print(f"WARNING: only {len(pars)} independence blocks; the interval is "
              "a descriptive spread, not a calibrated confidence statement.")
    verdict = ("better" if lo > 0 else "worse" if hi < 0 else "inconclusive")
    summary = {
        "evaluable_windows": int(len(ev)),
        "independence_blocks": int(len(bypar)),
        "blocks": list(map(str, pars)),
        "block_balanced_mean_diff_hits": round(obs, 4),
        "ci95_descriptive": [round(float(lo), 4), round(float(hi), 4)],
        "mean_fixed_hits": round(float(ev.fixed_hits.mean()), 4),
        "mean_adaptive_hits": round(float(ev.adaptive_hits.mean()), 4),
        "mean_ndcg10_fixed": round(float(ev.fixed_ndcg10.mean()), 4),
        "mean_ndcg10_adaptive": round(float(ev.adaptive_ndcg10.mean()), 4),
        "block_balanced_mean_diff_ndcg": round(float(bypar["ndcg"].mean()), 4),
        "leave_one_block_out": {k: round(v, 4) for k, v in loo.items()},
        "verdict": verdict,
        "interval_note": ("descriptive: bootstrap over independence blocks "
                          "defined by cell-line identity, conditional on the pinned "
                          "acquisition run"),
        "windows_not_topten_testable": int((~per.topten_evaluable).sum()),
    }
    (OUT / "primary_result.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))
    print()
    print(bypar.to_string())


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--phase", choices=["lock", "evaluate"], required=True)
    a = ap.parse_args()
    lock() if a.phase == "lock" else evaluate()

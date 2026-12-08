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
import prism_guard  # noqa: E402

prism_guard.install()
prism_guard.selftest()

import shared_ranker as sr  # noqa: E402

STUDY = Path(__file__).resolve().parent
OUT = STUDY / "outputs"
SEED = 20261208
N_BOOT = 10000
MIN_TOPTEN = 10


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()[:16]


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
    cand = pd.read_csv(OUT / "candidate_table.tsv", sep="\t", low_memory=False)
    lab1 = pd.read_csv(OUT / "entity_labels_gdsc1.tsv", sep="\t")
    g1 = lab1.set_index(["unit", "chemical_entity_id"]).obs_sel

    tables = {a: arm_table(cand, a) for a in ("fixed", "adaptive")}
    parents = sorted(cand.parent.dropna().unique())
    cols = sr.feature_columns(use_struct=True)

    models, preds = {}, {}
    for a, t in tables.items():
        t = t.copy()
        t["y_gdsc1"] = [g1.get((u, e), np.nan)
                        for u, e in zip(t.unit, t.chemical_entity_id)]
        preds[a] = []
        for p in parents:
            tr = t[(t.parent != p) & t.y_gdsc1.notna()]
            te = t[t.parent == p]
            if te.empty:
                continue
            m = sr.fit_fold(tr, "y_gdsc1", cols)
            models.setdefault(a, {})[p] = {k: m[k] for k in
                                           ("status", "digest", "C", "n_pairs",
                                            "inner_acc", "columns", "dropped")
                                           if k in m}
            s = sr.score(m, te)
            d = te[["unit", "parent", "window", "chemical_entity_id", "cmap_name",
                    "gene_rank", "structure_status"]].copy()
            d["model_score"] = s
            d["fold_status"] = m.get("status")
            d["fallback_original_rank"] = m.get("status") != "ok"
            preds[a].append(d)
        preds[a] = pd.concat(preds[a], ignore_index=True)
        # Deduplicate to entity level within cohort/window, then rank.
        preds[a] = (preds[a].sort_values("model_score", ascending=False)
                    .drop_duplicates(["unit", "window", "chemical_entity_id"]))
        preds[a]["new_rank"] = (preds[a].groupby(["unit", "window"])
                                .model_score.rank(ascending=False, method="first"))
        preds[a].to_csv(OUT / f"predictions_{a}.tsv", sep="\t", index=False)

    # Verification: identical evidence through both paths -> identical scores.
    same = tables["fixed"].equals(tables["adaptive"])
    lockrec = {
        "seed": SEED, "parents": parents,
        "arms": {a: {"rows": int(len(preds[a])),
                     "sha": sha(OUT / f"predictions_{a}.tsv"),
                     "folds": models.get(a, {})} for a in preds},
        "identical_input_tables": bool(same),
        "note": ("If identical_input_tables is true the arms acquired the same "
                 "evidence and the primary difference must be zero."),
    }
    (OUT / "predictions_locked.json").write_text(json.dumps(lockrec, indent=2, default=float))
    print(json.dumps({k: v for k, v in lockrec.items() if k != "arms"}, indent=2))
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

    lab2 = pd.read_csv(OUT / "entity_labels_gdsc2.tsv", sep="\t")
    y = lab2.set_index(["unit", "chemical_entity_id"]).obs_sel
    wv = pd.read_csv(OUT / "window_evaluability.tsv", sep="\t")

    rows = []
    preds = {a: pd.read_csv(OUT / f"predictions_{a}.tsv", sep="\t")
             for a in ("fixed", "adaptive")}
    for _, w in wv.iterrows():
        unit, window, parent = w.unit, w.window, w.parent
        sub = {}
        for a, P in preds.items():
            d = P[(P.unit == unit) & (P.window == window)].copy()
            d["obs_sel"] = [y.get((unit, e), np.nan) for e in d.chemical_entity_id]
            sub[a] = d
        meas = sub["fixed"].dropna(subset=["obs_sel"])
        n_meas = len(meas)
        rec = {"unit": unit, "parent": parent, "window": window,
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

    # Parent-balanced paired difference, bootstrap over parent blocks.
    bypar = ev.groupby("parent").agg(diff=("diff_hits", "mean"),
                                     ndcg=("diff_ndcg", "mean"),
                                     n_windows=("unit", "size"))
    obs = float(bypar["diff"].mean())
    rng = np.random.default_rng(SEED)
    pars = bypar.index.to_numpy()
    boot = np.array([bypar.loc[rng.choice(pars, len(pars), replace=True),
                               "diff"].mean() for _ in range(N_BOOT)])
    lo, hi = np.percentile(boot, [2.5, 97.5])

    loo = {p: float(bypar.drop(index=p)["diff"].mean()) for p in pars}
    verdict = ("better" if lo > 0 else "worse" if hi < 0 else "inconclusive")
    summary = {
        "evaluable_windows": int(len(ev)), "parents": int(len(bypar)),
        "parent_balanced_mean_diff_hits": round(obs, 4),
        "ci95_descriptive": [round(float(lo), 4), round(float(hi), 4)],
        "mean_fixed_hits": round(float(ev.fixed_hits.mean()), 4),
        "mean_adaptive_hits": round(float(ev.adaptive_hits.mean()), 4),
        "mean_ndcg10_fixed": round(float(ev.fixed_ndcg10.mean()), 4),
        "mean_ndcg10_adaptive": round(float(ev.adaptive_ndcg10.mean()), 4),
        "parent_balanced_mean_diff_ndcg": round(float(bypar["ndcg"].mean()), 4),
        "leave_one_parent_out": {k: round(v, 4) for k, v in loo.items()},
        "verdict": verdict,
        "interval_note": ("descriptive: 10 parents, conditional on the pinned "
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

#!/usr/bin/env python
"""TIER 2 (d): Deep-PK's actual training molecules vs the TDC test set we scored it on.

Every Deep-PK result in this run has carried the same caveat: its training composition is
unpublished, its source databases overlap TDC's, and the train/test gap probe of s19 cannot detect
a model trained on the whole dataset. That caveat was never a conclusion, only an admission that we
had not looked. Deep-PK's own data page publishes the per-endpoint train/validation/test splits, so
it can be looked up instead of argued about.

WHAT THIS DOES.

  1. Reads Deep-PK's published training molecules per endpoint and canonicalises them with the same
     RDKit path used for the TDC molecules, so the two sides are comparable. Overlap is reported
     both STRICT (full InChIKey: same stereochemistry, same protonation) and LOOSE (first InChIKey
     block only: same constitution, ignoring stereo and salt form). Loose is the one that matters
     for leakage - a model that has seen one enantiomer has seen the scaffold.

  2. Recomputes every endpoint verdict on the CLEAN subset: the TDC test molecules that do NOT
     appear anywhere in Deep-PK's train or validation split for the matching endpoint. All three
     models are rescored on that same subset, so the comparison stays three-way and like-for-like.

  3. Reports, per endpoint, whether Deep-PK's advantage survives.

This is the measurement s19's probe structurally could not make. s19 asked whether a model scores
better on train_val than on test, which is blind to a model trained on both; this asks directly
which molecules it was trained on.

ENDPOINT MAPPING is declared explicitly below with a reason per row, because the two projects name
things differently and a wrong pairing would manufacture or hide overlap. `cl` is deliberately NOT
mapped: Deep-PK's clearance is total systemic clearance, which is a different quantity from TDC's
hepatocyte and microsome clearance, as recorded in the crosswalk.

LIMITS. Only the endpoints whose Deep-PK dataset was downloadable are covered. The published splits
are what the paper's models were trained on; if the deployed service was retrained on more data, a
clean subset here could still be contaminated there - this measures the published composition, not
the server's. And removing overlap shrinks n, so some endpoints lose the power to resolve anything.

Outputs: deeppk_training_overlap.tsv, deeppk_clean_subset_metrics.tsv, s35_deeppk_overlap.json
"""
import csv
import importlib.util
import json
import os
import statistics as st
from collections import defaultdict
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger
from sklearn.metrics import roc_auc_score

RDLogger.DisableLog("rdApp.*")
RUN = Path(__file__).resolve().parents[1]
OUT = RUN / "outputs"
DPK = Path(os.environ.get("DEEPPK_DATA",
                          "/tmp/claude-1014/s/097404743524/scratchpad/deeppk_data/extracted"))
MODELS = ["minimol", "admet_ai", "deeppk"]
MIN_N = 10

# Deep-PK dataset name -> (TDC endpoint, why)
MAP = {
    "ames": ("ames", "both are the Ames mutagenicity assay"),
    "dili": ("dili", "both are drug-induced liver injury"),
    "herg": ("herg", "both are hERG blockade"),
    "pgp_substrate": ("pgp_broccatelli", "both are P-glycoprotein substrate classification"),
    "cyp2c9_substrate": ("cyp2c9_substrate_carbonmangels", "same CYP, same substrate task"),
    "cyp2d6_substrate": ("cyp2d6_substrate_carbonmangels", "same CYP, same substrate task"),
    "cyp3a4_substrate": ("cyp3a4_substrate_carbonmangels", "same CYP, same substrate task"),
    "cyp2c9_inhibitor": ("cyp2c9_veith", "TDC's veith sets are CYP inhibition"),
    "cyp2d6_inhibitor": ("cyp2d6_veith", "TDC's veith sets are CYP inhibition"),
    "cyp3a4_inhibitor": ("cyp3a4_veith", "TDC's veith sets are CYP inhibition"),
    "logd": ("lipophilicity_astrazeneca", "both are logD at pH 7.4"),
    "logs": ("solubility_aqsoldb", "both are aqueous solubility"),
    "caco2_reg": ("caco2_wang", "both are Caco-2 permeability"),
    "f20": ("bioavailability_ma", "both are oral bioavailability, thresholded"),
    "bbb_cns": ("bbb_martins", "both are blood-brain barrier penetration"),
    "hia": ("hia_hou", "both are human intestinal absorption"),
    "ppb": ("ppbr_az", "both are plasma protein binding"),
    "vd": ("vdss_lombardo", "both are steady-state volume of distribution"),
    "rat_acute_reg": ("ld50_zhu", "both are rat acute oral toxicity"),
}
NOT_MAPPED = {"cl": ("TDC's clearance endpoints are hepatocyte and microsome in-vitro clearance; "
                     "Deep-PK's `cl` is total systemic clearance - a different quantity, kept "
                     "separate throughout this run")}

_spec = importlib.util.spec_from_file_location("s23", Path(__file__).with_name("s23_call_audit.py"))
s23 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(s23)


def keys(smiles):
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return None, None
    ik = Chem.MolToInchiKey(m)
    return ik, (ik.split("-")[0] if ik else None)


def read_deeppk(ds):
    """endpoint -> {split: (strict_keys, loose_keys)}; unparseable SMILES counted."""
    out, bad = {}, 0
    for split in ("train", "val", "test"):
        p = DPK / f"{ds}_{split}.csv"
        if not p.exists():
            continue
        strict, loose = set(), set()
        with p.open() as f:
            for r in csv.DictReader(f):
                smi = r.get("smiles_standarized") or r.get("smiles") or ""
                a, b = keys(smi)
                if a is None:
                    bad += 1
                    continue
                strict.add(a)
                loose.add(b)
        out[split] = (strict, loose)
    return out, bad


def boot_diff(task, y, pa, pb, n_boot=2000, seed=20261207):
    """Bootstrap CI for metric(a) - metric(b) on the same molecules, oriented so positive = a better."""
    rng = np.random.default_rng(seed)
    y = np.asarray(y, float)
    pa, pb = np.asarray(pa, float), np.asarray(pb, float)
    n = len(y)
    if n < MIN_N:
        return None, None
    d = []
    for _ in range(n_boot):
        i = rng.integers(0, n, n)
        ya = y[i]
        if task == "classification":
            if len(set(ya)) < 2:
                continue
            va, vb = roc_auc_score(ya, pa[i]), roc_auc_score(ya, pb[i])
            d.append(va - vb)
        else:
            va = float(np.mean(np.abs(ya - pa[i])))
            vb = float(np.mean(np.abs(ya - pb[i])))
            d.append(vb - va)          # lower error is better, so flip
    if len(d) < 100:
        return None, None
    return float(np.quantile(d, 0.025)), float(np.quantile(d, 0.975))


def metric(task, y, p):
    if task == "classification":
        return roc_auc_score(y, p) if len(set(y)) > 1 else None
    return float(np.mean(np.abs(np.asarray(y, float) - np.asarray(p, float))))


def main():
    cross = list(csv.DictReader((OUT / "endpoint_crosswalk.tsv").open(), delimiter="\t"))
    tasks = {r["tdc_endpoint"]: r["task"] for r in cross}
    truth = s23.load_truth()
    preds = {"minimol": s23.load_minimol(),
             "admet_ai": s23.load_admet_ai(tasks)[0],
             "deeppk": s23.load_deeppk(cross)}
    excluded = {(r["endpoint"], r["model"]) for r in
                csv.DictReader((OUT / "call_audit_units_polarity.tsv").open(), delimiter="\t")
                if r["verdict"].startswith("NOT_COMPARABLE")}

    # TDC test molecules: inchikey -> loose key
    loose_of = {}
    for r in csv.DictReader((OUT / "minimol" / "molecules_tdc.tsv").open(), delimiter="\t"):
        if r["split"] == "test" and r["rdkit_inchikey"] not in loose_of:
            loose_of[r["rdkit_inchikey"]] = r["rdkit_inchikey"].split("-")[0]

    overlap_rows, clean_rows = [], []
    for ds, (ep, why) in sorted(MAP.items()):
        dp, bad = read_deeppk(ds)
        if not dp:
            overlap_rows.append(dict(deeppk_dataset=ds, tdc_endpoint=ep, mapping_reason=why,
                                     n_deeppk_train="NA", n_deeppk_val="NA", n_tdc_test="NA",
                                     n_overlap_strict="NA", n_overlap_loose="NA",
                                     pct_overlap_loose="NA",
                                     verdict="Deep-PK dataset not downloaded"))
            continue
        tr_s, tr_l = dp.get("train", (set(), set()))
        va_s, va_l = dp.get("val", (set(), set()))
        seen_s, seen_l = tr_s | va_s, tr_l | va_l

        y = truth.get(ep, {})
        scored = sorted(set(y) & set(preds["deeppk"].get(ep, {}))) if (ep, "deeppk") not in excluded else []
        n_test = len(scored)
        ov_s = [k for k in scored if k in seen_s]
        ov_l = [k for k in scored if loose_of.get(k, k.split("-")[0]) in seen_l]
        pct = (100 * len(ov_l) / n_test) if n_test else None
        overlap_rows.append(dict(
            deeppk_dataset=ds, tdc_endpoint=ep, mapping_reason=why,
            n_deeppk_train=len(tr_s), n_deeppk_val=len(va_s), n_tdc_test=n_test,
            n_overlap_strict=len(ov_s), n_overlap_loose=len(ov_l),
            pct_overlap_loose=f"{pct:.1f}" if pct is not None else "NA",
            verdict=("no molecules scored for this endpoint" if not n_test else
                     "SEVERE: most scored molecules were in Deep-PK's training data" if pct >= 50
                     else "substantial training overlap" if pct >= 20 else
                     "some training overlap" if pct > 0 else "no training overlap")))

        # rescoring on the clean subset, all three models on the same molecules
        task = tasks.get(ep)
        if not n_test or task is None:
            continue
        usable = [m for m in MODELS if preds[m].get(ep) and (ep, m) not in excluded]
        common = set(scored)
        for m in usable:
            common &= set(preds[m][ep])
        clean = sorted(k for k in common
                       if loose_of.get(k, k.split("-")[0]) not in seen_l)
        full = sorted(common)
        row = dict(tdc_endpoint=ep, task=task, metric="AUROC" if task == "classification" else "MAE",
                   models_scored="+".join(usable), n_full=len(full), n_clean=len(clean),
                   n_removed=len(full) - len(clean))
        better = max if task == "classification" else min
        fv, cv = {}, {}
        for m in MODELS:
            if m not in usable:
                row[f"{m}_full"] = row[f"{m}_clean"] = "excluded"
                continue
            a = metric(task, [y[k] for k in full], [preds[m][ep][k] for k in full]) if full else None
            b = (metric(task, [y[k] for k in clean], [preds[m][ep][k] for k in clean])
                 if len(clean) >= MIN_N else None)
            row[f"{m}_full"] = f"{a:.4f}" if a is not None else "NA"
            row[f"{m}_clean"] = f"{b:.4f}" if b is not None else "NA"
            if a is not None:
                fv[m] = a
            if b is not None:
                cv[m] = b
        bf = better(fv, key=fv.get) if fv else None
        bc = better(cv, key=cv.get) if cv else None
        row["best_full"] = bf or "NA"
        row["best_clean"] = bc or "NA"
        # A winner change on 20 compounds is not a winner change. Bootstrap the clean-subset gap
        # between the new winner and Deep-PK so the claim carries its own uncertainty.
        row["clean_CI_best_minus_deeppk"] = "NA"
        if len(clean) >= MIN_N and bc and "deeppk" in cv and bc != "deeppk":
            lo, hi = boot_diff(task, [y[k] for k in clean],
                               [preds[bc][ep][k] for k in clean],
                               [preds["deeppk"][ep][k] for k in clean])
            if lo is not None:
                row["clean_CI_best_minus_deeppk"] = f"[{lo:+.4f}, {hi:+.4f}]"
                row["clean_gap_resolved"] = "yes" if lo > 0 else "no"
        row.setdefault("clean_gap_resolved", "NA")

        if len(clean) < MIN_N:
            row["verdict"] = "no clean subset left to score"
        elif bf == bc:
            row["verdict"] = ("winner unchanged after removing Deep-PK's training molecules"
                              if row["n_removed"] else "no overlap to remove")
        else:
            res = row.get("clean_gap_resolved")
            row["verdict"] = (
                f"WINNER CHANGES: {bf} on the full test set, {bc} once Deep-PK's training "
                f"molecules are removed"
                + ("; gap resolved by bootstrap" if res == "yes" else
                   f"; but the clean-subset gap is NOT resolved at n={len(clean)}"
                   if res == "no" else ""))
        clean_rows.append(row)

    for ds, why in NOT_MAPPED.items():
        overlap_rows.append(dict(deeppk_dataset=ds, tdc_endpoint="NOT MAPPED", mapping_reason=why,
                                 n_deeppk_train="NA", n_deeppk_val="NA", n_tdc_test="NA",
                                 n_overlap_strict="NA", n_overlap_loose="NA",
                                 pct_overlap_loose="NA",
                                 verdict="deliberately not compared: different quantity"))

    def write(path, data, cols):
        with path.open("w") as f:
            f.write("\t".join(cols) + "\n")
            for r in data:
                f.write("\t".join(str(r.get(c, "NA")) for c in cols) + "\n")
        print(f"wrote {path} ({len(data)} rows)")

    write(OUT / "deeppk_training_overlap.tsv", overlap_rows,
          ["deeppk_dataset", "tdc_endpoint", "n_deeppk_train", "n_deeppk_val", "n_tdc_test",
           "n_overlap_strict", "n_overlap_loose", "pct_overlap_loose", "verdict",
           "mapping_reason"])
    write(OUT / "deeppk_clean_subset_metrics.tsv", clean_rows,
          ["tdc_endpoint", "task", "metric", "models_scored", "n_full", "n_clean", "n_removed"]
          + [f"{m}_{s}" for m in MODELS for s in ("full", "clean")]
          + ["best_full", "best_clean", "clean_CI_best_minus_deeppk",
             "clean_gap_resolved", "verdict"])

    ov = [r for r in overlap_rows if r["pct_overlap_loose"] != "NA"]
    scor = [r for r in clean_rows if r["verdict"] != "no clean subset left to score"]
    summary = dict(
        source="https://biosig.lab.uq.edu.au/deeppk/data (published train/val/test splits)",
        n_endpoints_mapped=len(MAP), n_endpoints_with_data=len(ov),
        n_endpoints_not_mapped=len(NOT_MAPPED),
        median_pct_overlap_loose=(round(st.median(float(r["pct_overlap_loose"]) for r in ov), 1)
                                  if ov else None),
        max_pct_overlap=(max((float(r["pct_overlap_loose"]), r["tdc_endpoint"]) for r in ov)
                         if ov else None),
        n_endpoints_overlap_above_50pct=sum(1 for r in ov if float(r["pct_overlap_loose"]) >= 50),
        n_endpoints_overlap_above_20pct=sum(1 for r in ov if float(r["pct_overlap_loose"]) >= 20),
        n_endpoints_zero_overlap=sum(1 for r in ov if float(r["pct_overlap_loose"]) == 0),
        total_tdc_test_molecules_scored=sum(int(r["n_tdc_test"]) for r in ov),
        total_in_deeppk_training=sum(int(r["n_overlap_loose"]) for r in ov),
        n_endpoints_rescored=len(scor),
        n_winner_changes=sum(1 for r in scor if r["verdict"].startswith("WINNER CHANGES")),
        n_winner_changes_bootstrap_resolved=sum(
            1 for r in scor if r["verdict"].startswith("WINNER CHANGES")
            and r.get("clean_gap_resolved") == "yes"),
        n_winner_unchanged=sum(1 for r in scor if r["verdict"].startswith("winner unchanged")),
        n_no_clean_subset=sum(1 for r in clean_rows
                              if r["verdict"] == "no clean subset left to score"),
        note=("Overlap is reported LOOSE (InChIKey first block: same constitution, ignoring stereo "
              "and salt form) because a model that has seen one enantiomer has seen the scaffold. "
              "The strict column is the same comparison on the full key."),
    )
    (OUT / "s35_deeppk_overlap.json").write_text(json.dumps(summary, indent=1, default=str) + "\n")
    print(json.dumps(summary, indent=1, default=str))


if __name__ == "__main__":
    main()

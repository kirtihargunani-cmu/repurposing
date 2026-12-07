#!/usr/bin/env python
"""TIER 1 (a): domain-conditioned accuracy.

s24 showed that most of our 278 production compounds sit outside the chemical neighbourhood of the
TDC test molecules the three-way accuracies were measured on. This script asks the follow-up
question directly: if the accuracy is recomputed using ONLY the test molecules that are near our
compounds, does it still say the same thing?

Method (Sheridan, J Chem Inf Model 2004; Tetko et al. 2008). For every TDC test molecule, take the
maximum ECFP4 Tanimoto to any of our 278 production entities. Keep the ones at or above a cutoff -
this is the subset of the benchmark that actually resembles what we score - and recompute each
model's metric on it. The unrestricted metric is reported beside it so the shift is visible.

Two cutoffs are run: 0.40 as primary (the conventional in-domain line, also used by s24) and 0.30
as a sensitivity check, because a single arbitrary cutoff deciding a verdict would not be evidence.

LIMITS, stated because they bound every number here.
  - This re-weights the benchmark; it does not add measurements. Where the near subset is small the
    metric is correspondingly noisy, and n is printed on every row for that reason. Rows with fewer
    than 25 near molecules are marked underpowered rather than read.
  - Similarity is one fingerprint and one cutoff. ECFP4 Tanimoto is the field default, not a
    statement about which molecules a given model actually generalises to.
  - It cannot create in-domain evidence where our compounds have no near neighbours at all.

Outputs: domain_conditioned_accuracy.tsv, s26_domain_conditioned.json
"""
import csv
import importlib.util
import json
import statistics as st
from collections import defaultdict
from pathlib import Path

import numpy as np
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import rdFingerprintGenerator
from sklearn.metrics import average_precision_score, roc_auc_score

RDLogger.DisableLog("rdApp.*")
RUN = Path(__file__).resolve().parents[1]
OUT = RUN / "outputs"
CUTOFFS = [0.40, 0.30]
MIN_NEAR = 25
MODELS = ["minimol", "admet_ai", "deeppk"]

_spec = importlib.util.spec_from_file_location("s23", Path(__file__).with_name("s23_call_audit.py"))
s23 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(s23)

GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)


def fp(smi):
    m = Chem.MolFromSmiles(smi)
    return GEN.GetFingerprint(m) if m is not None else None


def ours():
    """The distinct chemical entities behind the 1,497 ranked rows."""
    keep = {r["pert_id"] for r in csv.DictReader((OUT / "ranked_rows_with_admet.tsv").open(),
                                                 delimiter="\t")}
    fps = []
    for r in csv.DictReader((OUT / "chemical_identity.tsv").open(), delimiter="\t"):
        if r["pert_id"] not in keep:
            continue
        f = fp((r.get("model_smiles") or r.get("original_smiles") or "").strip())
        if f is not None:
            fps.append(f)
    return fps


def metric(task, y, p):
    """AUROC for classification, mean and median absolute error for regression."""
    if task == "classification":
        if len(set(y)) < 2:
            return None, None
        return roc_auc_score(y, p), average_precision_score(y, p)
    err = [abs(a - b) for a, b in zip(y, p)]
    return st.mean(err), st.median(err)


def main():
    cross = list(csv.DictReader((OUT / "endpoint_crosswalk.tsv").open(), delimiter="\t"))
    tasks = {r["tdc_endpoint"]: r["task"] for r in cross}
    truth = s23.load_truth()
    preds = {"minimol": s23.load_minimol(),
             "admet_ai": s23.load_admet_ai(tasks)[0],
             "deeppk": s23.load_deeppk(cross)}

    # Honour the call audit: a model x endpoint pair it marked NOT_COMPARABLE (Deep-PK returns a
    # half-life class probability where TDC measures hours) must not be scored here either, or the
    # probability gets differenced against hours and produces a meaningless "MAE".
    excluded = {(r["endpoint"], r["model"]) for r in
                csv.DictReader((OUT / "call_audit_units_polarity.tsv").open(), delimiter="\t")
                if r["verdict"].startswith("NOT_COMPARABLE")}
    print(f"excluded by the call audit as not comparable: {sorted(excluded)}")

    our_fps = ours()
    print(f"production entities with a structure: {len(our_fps)}")

    # TDC test molecules, with their max similarity to anything we score.
    test_smi = {}
    for r in csv.DictReader((OUT / "minimol" / "molecules_tdc.tsv").open(), delimiter="\t"):
        if r["split"] == "test":
            test_smi.setdefault(r["rdkit_inchikey"], r["canonical_smiles"])
    sim = {}
    for ik, smi in test_smi.items():
        f = fp(smi)
        sim[ik] = max(DataStructs.BulkTanimotoSimilarity(f, our_fps)) if f is not None else None
    have = [v for v in sim.values() if v is not None]
    print(f"TDC test molecules: {len(sim)}  median max-similarity to our panel: {st.median(have):.3f}")

    rows, flips = [], []
    for ep, task in sorted(tasks.items()):
        y = truth.get(ep, {})
        if not y:
            continue
        usable = [m for m in MODELS if preds[m].get(ep) and (ep, m) not in excluded]
        if len(usable) < 2:
            continue
        keys_all = sorted(set(y) & set.intersection(*[set(preds[m][ep]) for m in usable]))
        if len(keys_all) < 10:
            continue
        for cut in CUTOFFS:
            near = [k for k in keys_all if (sim.get(k) or 0) >= cut]
            scored = {}
            for m in usable:
                src = preds[m][ep]
                a_full = metric(task, [y[k] for k in keys_all], [src[k] for k in keys_all])
                a_near = metric(task, [y[k] for k in near], [src[k] for k in near]) \
                    if len(near) >= 2 else (None, None)
                scored[m] = (a_full, a_near)
            better = max if task == "classification" else min
            prim = {m: v[0][0] for m, v in scored.items() if v[0][0] is not None}
            prim_near = {m: v[1][0] for m, v in scored.items() if v[1][0] is not None}
            # for regression the robust read is the median error, which Deep-PK's blow-ups require
            rob_near = {m: v[1][1] for m, v in scored.items() if v[1][1] is not None}
            best_full = better(prim, key=prim.get) if prim else None
            best_near = better(prim_near, key=prim_near.get) if prim_near else None
            best_rob = (None if task == "classification" or not rob_near
                        else min(rob_near, key=rob_near.get))
            under = len(near) < MIN_NEAR
            flip = (best_full and best_near and best_full != best_near and not under)
            if flip:
                flips.append(dict(endpoint=ep, cutoff=cut, full=best_full, near=best_near,
                                  n_near=len(near)))
            r = dict(endpoint=ep, task=task, cutoff=f"{cut:.2f}",
                     metric="AUROC" if task == "classification" else "MAE",
                     models_scored="+".join(usable),
                     n_full=len(keys_all), n_near=len(near),
                     pct_of_test_in_domain=f"{len(near) / len(keys_all):.3f}")
            for m in MODELS:
                if m not in scored:
                    r[f"{m}_full"] = r[f"{m}_near"] = r[f"{m}_near_robust"] = "excluded"
                    continue
                (f0, f1), (n0, n1) = scored[m]
                r[f"{m}_full"] = f"{f0:.4f}" if f0 is not None else "NA"
                r[f"{m}_near"] = f"{n0:.4f}" if n0 is not None else "NA"
                r[f"{m}_near_robust"] = f"{n1:.4f}" if n1 is not None else "NA"
            r["best_full"] = best_full or "NA"
            r["best_near"] = best_near or "NA"
            r["best_near_robust"] = best_rob or "NA"
            r["verdict"] = ("UNDERPOWERED_in_domain" if under else
                            "VERDICT_FLIPS_in_domain" if flip else "same_winner_in_domain")
            rows.append(r)

    cols = (["endpoint", "task", "cutoff", "metric", "models_scored", "n_full", "n_near",
             "pct_of_test_in_domain"]
            + [f"{m}_{s}" for m in MODELS for s in ("full", "near", "near_robust")]
            + ["best_full", "best_near", "best_near_robust", "verdict"])
    p = OUT / "domain_conditioned_accuracy.tsv"
    with p.open("w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(str(r[c]) for c in cols) + "\n")
    print(f"wrote {p} ({len(rows)} rows)")

    prim = [r for r in rows if r["cutoff"] == "0.40"]
    powered = [r for r in prim if r["verdict"] != "UNDERPOWERED_in_domain"]
    summary = dict(
        cutoffs=CUTOFFS, min_near_for_a_verdict=MIN_NEAR,
        n_endpoints=len(prim),
        median_pct_of_test_in_domain=round(
            st.median(float(r["pct_of_test_in_domain"]) for r in prim), 3),
        n_endpoints_powered_in_domain=len(powered),
        n_endpoints_underpowered_in_domain=len(prim) - len(powered),
        n_verdict_flips=sum(1 for r in powered if r["verdict"] == "VERDICT_FLIPS_in_domain"),
        flips=[f for f in flips if f["cutoff"] == 0.40],
        note=("A flip means the model with the best metric on the whole TDC test split is not the "
              "model with the best metric on the part of it that resembles our compounds."),
    )
    (OUT / "s26_domain_conditioned.json").write_text(json.dumps(summary, indent=1) + "\n")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()

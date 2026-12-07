#!/usr/bin/env python
"""TIER 1 (f): how much does a random split inflate a reported accuracy?

This is the single largest reason the three models' published numbers are not comparable. ADMET-AI
reports on the TDC ADMET Benchmark Group's official splits; Deep-PK's paper describes a random
8:1:1 split. A random split puts near-identical analogues on both sides, so the test set is
partially a memory test. Everywhere else in this run that difference is carried as a qualitative
caveat - "Deep-PK's own figures are optimistic relative to scaffold-split evaluation". Here it gets
a number.

Method. MiniMol is the only arm we can retrain, which makes it the only arm that can answer this.
Its frozen 512-d embeddings are held fixed and a ridge head is refit twice per endpoint:

  - on the OFFICIAL TDC train_val split, scored on the official test set;
  - on RANDOM repartitions of exactly the same molecules at exactly the same train/test sizes,
    scored on the held-out random test set, averaged over several seeds.

The difference is the split effect with model, features, molecules and sample sizes all held
constant. Nothing varies but which molecules land on which side.

The official split is not assumed to be scaffold-based - it is measured. For each endpoint the
fraction of test Bemis-Murcko scaffolds that also appear in train_val is reported, beside the same
fraction under a random split. If the official split is scaffold-based that number will be near
zero while the random one is high, and the inflation can be attributed to analogue leakage rather
than to chance.

LIMIT. This measures the split effect for a ridge head on frozen embeddings. A larger model with
more capacity to memorise would show a LARGER gap, not a smaller one, so the figure here is better
read as a lower bound on what a random split buys a purpose-trained network.

Outputs: split_sensitivity.tsv, s31_split_sensitivity.json
"""
import csv
import importlib.util
import json
import statistics as st
from collections import defaultdict
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")
RUN = Path(__file__).resolve().parents[1]
OUT = RUN / "outputs"
SEEDS = [20261207, 20261208, 20261209, 20261210, 20261211]
MIN_TEST = 30

_spec = importlib.util.spec_from_file_location("s19", Path(__file__).with_name("s19_overlap_audit.py"))
s19 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(s19)


def scaffold(smi):
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return None
    try:
        return MurckoScaffold.MurckoScaffoldSmiles(mol=m)
    except Exception:
        return None


def main():
    tasks = {r["tdc_endpoint"]: r["task"] for r in
             csv.DictReader((OUT / "endpoint_crosswalk.tsv").open(), delimiter="\t")}
    truth = s19.load_truth()

    z = np.load(OUT / "minimol" / "minimol_features.npz", allow_pickle=True)
    smiles, X = z["smiles"], z["X"].astype(np.float64)
    row_of_smiles = {s: i for i, s in enumerate(smiles)}
    row_of_key, smi_of_key = {}, {}
    for r in csv.DictReader((OUT / "minimol" / "molecules_tdc.tsv").open(), delimiter="\t"):
        i = row_of_smiles.get(r["canonical_smiles"])
        if i is not None:
            row_of_key[r["rdkit_inchikey"]] = i
            smi_of_key[r["rdkit_inchikey"]] = r["canonical_smiles"]

    scaf_cache = {}

    def scaf(k):
        if k not in scaf_cache:
            scaf_cache[k] = scaffold(smi_of_key.get(k, ""))
        return scaf_cache[k]

    def leak(tr_keys, te_keys):
        trs = {scaf(k) for k in tr_keys} - {None}
        tes = [scaf(k) for k in te_keys]
        tes = [s for s in tes if s is not None]
        return (sum(1 for s in tes if s in trs) / len(tes)) if tes else None

    rows = []
    for ep, byspl in sorted(truth.items()):
        task = tasks.get(ep)
        tr = {k: v for k, v in byspl.get("train_val", {}).items() if k in row_of_key}
        te = {k: v for k, v in byspl.get("test", {}).items() if k in row_of_key}
        if len(te) < MIN_TEST or len(tr) < 50:
            continue
        score = s19.auroc if task == "classification" else s19.mae
        better_is_high = task == "classification"

        trk, tek = sorted(tr), sorted(te)
        Xtr = X[[row_of_key[k] for k in trk]]
        ytr = np.array([tr[k] for k in trk], float)
        Xte = X[[row_of_key[k] for k in tek]]
        yte = np.array([te[k] for k in tek], float)
        if task == "classification" and (len(set(ytr)) < 2 or len(set(yte)) < 2):
            continue

        w = s19.fit_ridge(Xtr, ytr)
        s_off = score(yte, s19.apply_ridge(w, Xte))
        if s_off is None:
            continue
        leak_off = leak(trk, tek)

        allk = trk + tek
        Xall = np.vstack([Xtr, Xte])
        yall = np.concatenate([ytr, yte])
        n_te = len(tek)
        rnd, leak_rnd = [], []
        for seed in SEEDS:
            rng = np.random.default_rng(seed)
            idx = rng.permutation(len(allk))
            ti, si = idx[:n_te], idx[n_te:]
            if task == "classification" and (len(set(yall[si])) < 2 or len(set(yall[ti])) < 2):
                continue
            w2 = s19.fit_ridge(Xall[si], yall[si])
            v = score(yall[ti], s19.apply_ridge(w2, Xall[ti]))
            if v is not None:
                rnd.append(v)
                leak_rnd.append(leak([allk[i] for i in si], [allk[i] for i in ti]))
        if not rnd:
            continue
        s_rnd = st.mean(rnd)
        delta = (s_rnd - s_off) if better_is_high else (s_off - s_rnd)  # positive = random flatters
        rows.append(dict(
            endpoint=ep, task=task, metric="AUROC" if better_is_high else "MAE",
            n_train_val=len(trk), n_test=len(tek),
            official_split_score=f"{s_off:.4f}", random_split_score=f"{s_rnd:.4f}",
            random_split_sd=f"{st.pstdev(rnd):.4f}" if len(rnd) > 1 else "NA",
            n_seeds=len(rnd),
            inflation_from_random_split=f"{delta:+.4f}",
            # Absolute MAE deltas are not comparable across endpoints with different units, so a
            # relative figure is given alongside: the percentage of the official-split error that
            # a random split removes.
            relative_inflation_pct=(f"{100 * delta / s_off:+.1f}" if not better_is_high and s_off
                                    else "NA"),
            scaffold_leak_official=f"{leak_off:.3f}" if leak_off is not None else "NA",
            scaffold_leak_random=(f"{st.mean(leak_rnd):.3f}" if leak_rnd and
                                  all(v is not None for v in leak_rnd) else "NA"),
            verdict=("random split flatters the model" if delta > 0.01 else
                     "no material split effect" if abs(delta) <= 0.01 else
                     "official split flatters the model")))

    cols = ["endpoint", "task", "metric", "n_train_val", "n_test", "official_split_score",
            "random_split_score", "random_split_sd", "n_seeds", "inflation_from_random_split",
            "relative_inflation_pct",
            "scaffold_leak_official", "scaffold_leak_random", "verdict"]
    p = OUT / "split_sensitivity.tsv"
    with p.open("w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(str(r[c]) for c in cols) + "\n")
    print(f"wrote {p} ({len(rows)} rows)")

    cls = [r for r in rows if r["task"] == "classification"]
    reg = [r for r in rows if r["task"] != "classification"]
    lo = [float(r["scaffold_leak_official"]) for r in rows if r["scaffold_leak_official"] != "NA"]
    lr = [float(r["scaffold_leak_random"]) for r in rows if r["scaffold_leak_random"] != "NA"]
    summary = dict(
        n_endpoints=len(rows), seeds=SEEDS,
        median_scaffold_leak_official_split=round(st.median(lo), 3) if lo else None,
        median_scaffold_leak_random_split=round(st.median(lr), 3) if lr else None,
        median_AUROC_inflation_from_random_split=(
            round(st.median(float(r["inflation_from_random_split"]) for r in cls), 4)
            if cls else None),
        n_classification_endpoints=len(cls),
        median_regression_error_reduction_pct=(
            round(st.median(float(r["relative_inflation_pct"]) for r in reg
                            if r["relative_inflation_pct"] != "NA"), 1) if reg else None),
        largest_AUROC_inflations=sorted(
            ((r["endpoint"], r["inflation_from_random_split"], r["official_split_score"],
              r["random_split_score"]) for r in cls),
            key=lambda x: -float(x[1]))[:4],
        n_regression_endpoints=len(reg),
        n_endpoints_random_flatters=sum(1 for r in rows
                                        if r["verdict"] == "random split flatters the model"),
        reading=("A positive inflation means the same model, same features and same sample sizes "
                 "score better when the split is random. It is the premium a paper collects by "
                 "not using a scaffold split, and it is why Deep-PK's published figures cannot be "
                 "set beside ADMET-AI's."),
        limit=("Measured with a ridge head on frozen embeddings. A higher-capacity model has more "
               "to gain from analogue leakage, so treat this as a lower bound."),
    )
    (OUT / "s31_split_sensitivity.json").write_text(json.dumps(summary, indent=1) + "\n")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()

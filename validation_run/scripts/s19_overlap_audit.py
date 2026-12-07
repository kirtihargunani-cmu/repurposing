#!/usr/bin/env python
"""SPEC step 3.5: empirical training-overlap audit.

The three models stand in different documented relationships to the TDC ADMET data:

  minimol   frozen embeddings; the heads were fit HERE on the TDC train_val split only.
  admet_ai  Chemprop-RDKit, trained by its authors on the TDC ADMET Benchmark Group.
  deeppk    hosted predictor; per-endpoint training composition is not published.

Provenance alone does not say whether an evaluation is inflated, so this script measures it.

THE PROBE. A model that was fit on a set of labelled molecules reproduces those labels better
than it predicts unseen ones. So for each endpoint we score each model separately on the TDC
train_val molecules and on the TDC test molecules, and report the gap. This is possible because
the ADMET-AI and Deep-PK prediction runs cover molecules that are in the *test* split of one
endpoint and the *train_val* split of another, which gives both partitions for the same shipped
model without re-running anything.

POSITIVE CONTROL. The probe is only meaningful if it can detect exposure when exposure is known
to exist. MiniMol supplies that control: its heads are refit here on train_val with the frozen
embeddings and then scored in-sample on train_val and out-of-sample on test. Whatever gap that
produces is the probe's response to genuine, certain exposure, and is the yardstick for reading
the ADMET-AI and Deep-PK gaps.

WHAT THE PROBE CANNOT DO. It detects training on train_val-but-not-test, which is the official
benchmark protocol. It CANNOT detect a model trained on the whole dataset, test split included:
such a model is equally exposed to both partitions and shows no gap. That case has to be argued
from the absolute level instead - a model reproducing labels it was fit on scores far above
honest generalisation - so absolute values are reported next to the gaps.
"""
import csv
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

RUN = Path(__file__).resolve().parents[1]
OUT = RUN / "outputs"
SCRATCH = Path("/tmp/claude-1014/s/097404743524/scratchpad")
MIN_N = 30          # per-partition floor; below this a gap is not interpretable
SEED = 20261207


def auroc(y, p):
    y, p = np.asarray(y, float), np.asarray(p, float)
    pos, neg = p[y == 1], p[y == 0]
    if len(pos) == 0 or len(neg) == 0:
        return None
    return float((np.sum(pos[:, None] > neg[None, :])
                  + 0.5 * np.sum(pos[:, None] == neg[None, :])) / (len(pos) * len(neg)))


def mae(y, p):
    return float(np.mean(np.abs(np.asarray(y, float) - np.asarray(p, float))))


def load_truth():
    """endpoint -> split -> inchikey -> y, dropping inchikeys with conflicting duplicate labels."""
    acc = defaultdict(lambda: defaultdict(list))
    split_of = {}
    for r in csv.DictReader((OUT / "minimol" / "molecules_tdc.tsv").open(), delimiter="\t"):
        try:
            y = float(r["y"])
        except ValueError:
            continue
        acc[r["endpoint"]][r["rdkit_inchikey"]].append(y)
        split_of[(r["endpoint"], r["rdkit_inchikey"])] = r["split"]
    truth = defaultdict(lambda: defaultdict(dict))
    for ep, d in acc.items():
        for k, ys in d.items():
            if len(set(ys)) != 1:          # same molecule, contradictory labels: unusable
                continue
            truth[ep][split_of[(ep, k)]][k] = ys[0]
    return truth


def fit_ridge(X, y, lam=1.0):
    Xb = np.hstack([X, np.ones((len(X), 1), np.float64)])
    A = Xb.T @ Xb + lam * np.eye(Xb.shape[1])
    A[-1, -1] -= lam                        # do not penalise the intercept
    return np.linalg.solve(A, Xb.T @ y)


def apply_ridge(w, X):
    return np.hstack([X, np.ones((len(X), 1), np.float64)]) @ w


def minimol_control(truth, tasks):
    """Refit heads on train_val from frozen embeddings; score in-sample vs out-of-sample.

    A ridge head is used for both tasks. For classification its continuous output is a ranking
    score, which is all AUROC needs. This is an independent control fit, not a reproduction of
    the evaluation heads; its only job is to show how large a gap certain exposure produces.
    """
    z = np.load(OUT / "minimol" / "minimol_features.npz", allow_pickle=True)
    smiles, X = z["smiles"], z["X"].astype(np.float64)
    # map smiles -> row, then inchikey -> row via the molecule table
    row_of_smiles = {s: i for i, s in enumerate(smiles)}
    row_of_key = {}
    for r in csv.DictReader((OUT / "minimol" / "molecules_tdc.tsv").open(), delimiter="\t"):
        i = row_of_smiles.get(r["canonical_smiles"])
        if i is not None:
            row_of_key[r["rdkit_inchikey"]] = i

    out = []
    for ep, byspl in sorted(truth.items()):
        tv, te = byspl.get("train_val", {}), byspl.get("test", {})
        ktv = [k for k in tv if k in row_of_key]
        kte = [k for k in te if k in row_of_key]
        if len(ktv) < MIN_N or len(kte) < MIN_N:
            continue
        Xtv = X[[row_of_key[k] for k in ktv]]
        ytv = np.array([tv[k] for k in ktv])
        Xte = X[[row_of_key[k] for k in kte]]
        yte = np.array([te[k] for k in kte])
        mu, sd = Xtv.mean(0), Xtv.std(0) + 1e-8
        w = fit_ridge((Xtv - mu) / sd, ytv)
        ptv, pte = apply_ridge(w, (Xtv - mu) / sd), apply_ridge(w, (Xte - mu) / sd)
        binary = tasks[ep] == "classification"
        f = auroc if binary else mae
        a, b = f(ytv, ptv), f(yte, pte)
        if a is None or b is None:
            continue
        gap = (a - b) if binary else (b - a)
        out.append(dict(model="minimol_control_refit", endpoint=ep, task=tasks[ep],
                        metric="AUROC" if binary else "MAE",
                        n_train_val=len(ktv), n_test=len(kte),
                        score_train_val=f"{a:.4f}", score_test=f"{b:.4f}",
                        gap_favouring_train_val=f"{gap:+.4f}",
                        exposure="CERTAIN: these heads were fit on exactly these train_val labels"))
    return out


def shipped_model_gaps(truth, tasks, preds, model_name, exposure):
    out = []
    for ep, byspl in sorted(truth.items()):
        pe = preds.get(ep, {})
        if not pe:
            continue
        tv = [(y, pe[k]) for k, y in byspl.get("train_val", {}).items() if k in pe]
        te = [(y, pe[k]) for k, y in byspl.get("test", {}).items() if k in pe]
        if len(tv) < MIN_N or len(te) < MIN_N:
            continue
        binary = tasks[ep] == "classification"
        f = auroc if binary else mae
        a = f([y for y, _ in tv], [p for _, p in tv])
        b = f([y for y, _ in te], [p for _, p in te])
        if a is None or b is None:
            continue
        gap = (a - b) if binary else (b - a)
        out.append(dict(model=model_name, endpoint=ep, task=tasks[ep],
                        metric="AUROC" if binary else "MAE",
                        n_train_val=len(tv), n_test=len(te),
                        score_train_val=f"{a:.4f}", score_test=f"{b:.4f}",
                        gap_favouring_train_val=f"{gap:+.4f}", exposure=exposure))
    return out


def load_admet_ai(tasks):
    f = SCRATCH / "admetai" / "tdc_test_admetai.csv"
    rd = csv.DictReader(f.open())
    low = {c.lower(): c for c in rd.fieldnames}
    cols = {ep: low[ep.lower()] for ep in tasks if ep.lower() in low}
    preds = defaultdict(dict)
    for r in rd:
        for ep, c in cols.items():
            try:
                preds[ep][r["inchikey"]] = float(r[c])
            except (ValueError, KeyError):
                pass
    return preds


def load_deeppk(tasks):
    field2ep = {r["deeppk_field"]: r["tdc_endpoint"]
                for r in csv.DictReader((OUT / "endpoint_crosswalk.tsv").open(), delimiter="\t")
                if r["deeppk_status"] in ("comparable", "convertible")}
    preds = defaultdict(dict)
    f = OUT / "deeppk_predictions_long.tsv"
    if not f.exists():
        return preds
    for r in csv.DictReader(f.open(), delimiter="\t"):
        ep = field2ep.get(r["deeppk_field"])
        if not ep or r["identity_status"] != "identity_ok":
            continue
        v = r["probability"] if r["task"] == "classification" else r["prediction"]
        try:
            preds[ep][r["submitted_inchikey"]] = float(v)
        except (ValueError, TypeError):
            pass
    return preds


def main():
    tasks = {r["tdc_endpoint"]: r["task"] for r in
             csv.DictReader((OUT / "endpoint_crosswalk.tsv").open(), delimiter="\t")}
    truth = load_truth()

    rows = []
    rows += minimol_control(truth, tasks)
    rows += shipped_model_gaps(truth, tasks, load_admet_ai(tasks), "admet_ai",
                               "DOCUMENTED: authors trained on the TDC ADMET Benchmark Group")
    rows += shipped_model_gaps(truth, tasks, load_deeppk(tasks), "deeppk",
                               "UNKNOWN: per-endpoint training composition not published")

    out = OUT / "training_overlap_audit.tsv"
    cols = ["model", "endpoint", "task", "metric", "n_train_val", "n_test",
            "score_train_val", "score_test", "gap_favouring_train_val", "exposure"]
    with out.open("w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(str(r[c]) for c in cols) + "\n")

    summary = {}
    for m in sorted({r["model"] for r in rows}):
        g = [float(r["gap_favouring_train_val"]) for r in rows if r["model"] == m
             and r["metric"] == "AUROC"]
        if g:
            summary[m] = {"n_endpoints_auroc": len(g),
                          "median_auroc_gap": round(float(np.median(g)), 4),
                          "max_auroc_gap": round(max(g), 4)}
    (OUT / "s19_overlap_audit.json").write_text(json.dumps(
        {"min_n_per_partition": MIN_N, "summary": summary,
         "probe_limitation": "cannot detect training on the full dataset including test; "
                             "that case shows no gap and must be read from absolute level"},
        indent=2) + "\n")
    print(f"wrote {out} ({len(rows)} rows)")
    for m, s in summary.items():
        print(f"  {m}: median AUROC gap {s['median_auroc_gap']:+.4f} "
              f"over {s['n_endpoints_auroc']} endpoints (max {s['max_auroc_gap']:+.4f})")


if __name__ == "__main__":
    main()

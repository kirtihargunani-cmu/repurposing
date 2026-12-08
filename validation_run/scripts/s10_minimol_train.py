#!/usr/bin/env python
"""Train one prediction head per TDC ADMET endpoint on MiniMol features.

This exists because MiniMol ships embeddings and no task heads. Owning the training loop is what
lets us emit the three fields ADMET-AI leaves 100% empty in the spec schema:

  calibrated_probability  - isotonic regression fit on the held-out validation fold, never on
                            test, and never on the training fold the head already memorised.
  interval_lower/upper    - split-conformal intervals from validation residuals. These have a
                            finite-sample coverage guarantee under exchangeability, which is a
                            real claim, unlike an ensemble spread (which only measures how much
                            five models disagree with each other).
  train-set membership    - recorded in s11 by exact InChIKey against this endpoint's training
                            split, so a confident prediction on a memorised molecule is visible
                            as such rather than being read as evidence.

Protocol follows the TDC Benchmark Group exactly: five seeds, the official default train/valid
split, evaluation on the untouched test split via group.evaluate_many, which also selects the
official metric per endpoint (AUROC / AUPRC / MAE / Spearman). We do NOT choose the metric.

Usage:
  python s10_minimol_train.py                      # all 22 endpoints, 5 seeds
  python s10_minimol_train.py --tasks dili herg    # subset
"""
import argparse
import json
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import torch
import torch.nn as nn

RUN = Path(__file__).resolve().parents[1]
OUT = RUN / "outputs" / "minimol"
TDC_DIR = RUN / "cache" / "tdc"

CLASSIFICATION = {
    "bioavailability_ma", "hia_hou", "pgp_broccatelli", "bbb_martins",
    "cyp2c9_veith", "cyp2d6_veith", "cyp3a4_veith",
    "cyp2c9_substrate_carbonmangels", "cyp2d6_substrate_carbonmangels",
    "cyp3a4_substrate_carbonmangels", "herg", "ames", "dili",
}
SEEDS = [1, 2, 3, 4, 5]
INTERVAL_LEVEL = 0.9


class Head(nn.Module):
    """Small MLP on frozen 512-dim MiniMol features. Deliberately small: the features are
    pretrained and the TDC datasets run from ~500 to ~13,000 molecules, so a large head would
    overfit the smaller endpoints rather than learn anything the embedding does not already hold."""

    def __init__(self, d_in=512, hidden=256, dropout=0.2):
        super().__init__()
        self.net = nn.Sequential(
            nn.Linear(d_in, hidden), nn.BatchNorm1d(hidden), nn.ReLU(), nn.Dropout(dropout),
            nn.Linear(hidden, hidden // 2), nn.ReLU(), nn.Dropout(dropout),
            nn.Linear(hidden // 2, 1))

    def forward(self, x):
        return self.net(x).squeeze(-1)


def fit_head(Xtr, ytr, Xva, yva, is_clf, epochs=300, patience=40, seed=0):
    """Train with early stopping on the validation fold. Returns the best-epoch model."""
    torch.manual_seed(seed)
    model = Head(Xtr.shape[1])
    opt = torch.optim.AdamW(model.parameters(), lr=1e-3, weight_decay=1e-4)
    lossf = nn.BCEWithLogitsLoss() if is_clf else nn.MSELoss()
    Xtr_t, Xva_t = torch.tensor(Xtr), torch.tensor(Xva)
    ytr_t, yva_t = torch.tensor(ytr, dtype=torch.float32), torch.tensor(yva, dtype=torch.float32)
    best, best_state, bad = np.inf, None, 0
    n = len(Xtr_t)
    bs = min(128, max(16, n // 8))
    for ep in range(epochs):
        model.train()
        perm = torch.randperm(n)
        for i in range(0, n, bs):
            idx = perm[i:i + bs]
            if len(idx) < 2:          # BatchNorm needs >1 sample
                continue
            opt.zero_grad()
            loss = lossf(model(Xtr_t[idx]), ytr_t[idx])
            loss.backward()
            opt.step()
        model.eval()
        with torch.no_grad():
            vl = lossf(model(Xva_t), yva_t).item()
        if vl < best - 1e-5:
            best, best_state, bad = vl, {k: v.clone() for k, v in model.state_dict().items()}, 0
        else:
            bad += 1
            if bad >= patience:
                break
    if best_state:
        model.load_state_dict(best_state)
    model.eval()
    return model


def predict(model, X):
    with torch.no_grad():
        return model(torch.tensor(X)).numpy()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tasks", nargs="*", default=None)
    a = ap.parse_args()

    from tdc.benchmark_group import admet_group
    from sklearn.isotonic import IsotonicRegression

    z = np.load(OUT / "minimol_features.npz", allow_pickle=True)
    feat = {s: i for i, s in enumerate(z["smiles"])}
    X_all = z["X"]
    mols = pd.read_csv(OUT / "molecules_tdc.tsv", sep="\t")
    smi_of = dict(zip(zip(mols.endpoint, mols.split, mols.tdc_drug_id), mols.canonical_smiles))

    def embed(df, name, split):
        """Map a TDC dataframe to feature rows, dropping molecules RDKit could not parse."""
        rows, keep = [], []
        for i, r in enumerate(df.itertuples()):
            s = smi_of.get((name, split, r.Drug_ID))
            if s is not None and s in feat:
                rows.append(feat[s]); keep.append(i)
        return X_all[rows], df.iloc[keep]

    g = admet_group(path=str(TDC_DIR))
    tasks = a.tasks or sorted({*CLASSIFICATION, *mols.endpoint.unique()} & set(mols.endpoint))
    preds_per_seed, per_task = [{} for _ in SEEDS], {}

    for name in tasks:
        is_clf = name in CLASSIFICATION
        b = g.get(name)
        Xte, te = embed(b["test"], name, "test")
        task_rec = {"endpoint": name, "task_type": "classification" if is_clf else "regression",
                    "n_train_val": len(b["train_val"]), "n_test": len(te), "seeds": []}
        for si, seed in enumerate(SEEDS):
            tr, va = g.get_train_valid_split(benchmark=name, split_type="default", seed=seed)
            Xtr, tr = embed(tr, name, "train_val")
            Xva, va = embed(va, name, "train_val")
            ytr, yva = tr.Y.values.astype(np.float32), va.Y.values.astype(np.float32)

            mu, sd = (0.0, 1.0) if is_clf else (float(ytr.mean()), float(ytr.std()) or 1.0)
            m = fit_head(Xtr, (ytr - mu) / sd, Xva, (yva - mu) / sd, is_clf, seed=seed)

            raw_va, raw_te = predict(m, Xva), predict(m, Xte)
            if is_clf:
                p_va = 1 / (1 + np.exp(-raw_va))
                p_te = 1 / (1 + np.exp(-raw_te))
                # Calibrate on validation only. Fitting this on train would just relearn the
                # head's own overconfidence; fitting it on test would leak the benchmark.
                iso = IsotonicRegression(out_of_bounds="clip", y_min=0, y_max=1).fit(p_va, yva)
                np.save(OUT / f"head_{name}_seed{seed}_calib_x.npy", np.asarray(iso.X_thresholds_))
                np.save(OUT / f"head_{name}_seed{seed}_calib_y.npy", np.asarray(iso.y_thresholds_))
                yhat_te = p_te
                conformal_q = None
            else:
                yhat_va, yhat_te = raw_va * sd + mu, raw_te * sd + mu
                # Split conformal: the (1-alpha) quantile of |residual| on the validation fold,
                # with the finite-sample correction. Gives >= 90% marginal coverage under
                # exchangeability - a guarantee an ensemble standard deviation does not provide.
                res = np.abs(yva - yhat_va)
                k = int(np.ceil((len(res) + 1) * INTERVAL_LEVEL))
                conformal_q = float(np.sort(res)[min(k, len(res)) - 1])
            preds_per_seed[si][name] = yhat_te
            torch.save(m.state_dict(), OUT / f"head_{name}_seed{seed}.pt")
            task_rec["seeds"].append({"seed": seed, "n_train": len(tr), "n_valid": len(va),
                                      "target_mean": mu, "target_sd": sd,
                                      "conformal_q": conformal_q})
        per_task[name] = task_rec
        print(f"trained {name} ({task_rec['task_type']}, n_test={len(te)})", flush=True)

    res = g.evaluate_many(preds_per_seed)
    rows = []
    for name, rec in per_task.items():
        metric_vals = res.get(name)
        rec["tdc_metric_mean"], rec["tdc_metric_std"] = (metric_vals if metric_vals else (None, None))
        rows.append({"endpoint": name, "task_type": rec["task_type"],
                     "n_train_val": rec["n_train_val"], "n_test": rec["n_test"],
                     "minimol_metric_mean": rec["tdc_metric_mean"],
                     "minimol_metric_std": rec["tdc_metric_std"]})
    pd.DataFrame(rows).sort_values("endpoint").to_csv(
        OUT / "minimol_endpoint_performance.tsv", sep="\t", index=False)

    meta = {"step": "s10_minimol_train", "run_at": datetime.now(timezone.utc).isoformat(),
            "seeds": SEEDS, "interval_level": INTERVAL_LEVEL, "n_endpoints": len(per_task),
            "protocol": ("TDC Benchmark Group default split, 5 seeds; metric chosen by "
                         "group.evaluate_many, not by us. Calibration and conformal quantiles "
                         "are fit on the validation fold only."),
            "per_task": per_task}
    (OUT / "s10_training.json").write_text(json.dumps(meta, indent=2, default=str))
    print(pd.DataFrame(rows).sort_values("endpoint").to_string(index=False))


if __name__ == "__main__":
    main()

#!/usr/bin/env python
"""The shared frozen scorer for both arms (pilot section 3, "Shared scorer").

FROZEN BEFORE ACQUISITION. Column names, units, missing-value treatment,
regularization grid, model selection and support requirements are fixed here and
must not change once either arm has run.

Model: L2-penalized pairwise logistic regression on within-cohort/window drug
pairs with unequal GDSC1 responses. One fit per outer (leave-one-parent-out)
fold, on a single arm-neutral training feature snapshot. The same fitted fold
model scores both arms' acquired evidence tables, so passing an identical
evidence table through both paths reproduces identical scores and ranks.

Feature blocks
  base         always available; supplies scores for rows with no structure
    layered_T, layered_D, layered_A, layered_O   target/dependency/alteration/overactivity
    layered_n_axes, layered_pct, gene_pct        reversal strength and breadth
    n_lines, n_conditions                        line support
  admet        permeability / efflux / solubility, per exact entity
    admet_Solubility_AqSolDB, admet_Pgp_Broccatelli, admet_Lipophilicity_AstraZeneca
  structural   acquired; construct-matched, only where estimable
    boltz_affinity_pred_value, boltz_affinity_probability_binary, boltz_ligand_iptm

Missing-value treatment: a missing feature is mean-imputed to the training
fold's mean (i.e. contributes nothing after standardization) and flagged by a
companion `*__miss` indicator, so an absent structure is never read as zero
affinity (design: "It is never assigned zero affinity"). A block whose training
support is below MIN_SUPPORT is reported as evidence but carries no fitted
coefficient, preserving the common base score.
"""
from __future__ import annotations

import hashlib
import json

import numpy as np
import pandas as pd

SEED = 20261208

BASE_FEATURES = ["layered_T", "layered_D", "layered_A", "layered_O",
                 "layered_n_axes", "layered_pct", "gene_pct",
                 "n_lines", "n_conditions"]
ADMET_FEATURES = ["admet_Solubility_AqSolDB", "admet_Pgp_Broccatelli",
                  "admet_Lipophilicity_AstraZeneca"]
STRUCT_FEATURES = ["boltz_affinity_pred_value", "boltz_affinity_probability_binary",
                   "boltz_ligand_iptm"]

# A block needs this many training rows with the feature observed to be fitted.
MIN_SUPPORT = 30
# L2 grid, selected by GDSC1-only inner grouped comparison (grouped by parent).
C_GRID = [0.01, 0.03, 0.1, 0.3, 1.0, 3.0]
MIN_PAIRS = 20  # a fold needs this many training pairs to fit at all


def feature_columns(use_struct: bool = True) -> list[str]:
    cols = list(BASE_FEATURES) + list(ADMET_FEATURES)
    if use_struct:
        cols += list(STRUCT_FEATURES)
    return cols


def _design(df: pd.DataFrame, cols: list[str]) -> pd.DataFrame:
    """Numeric design matrix with explicit missingness indicators."""
    X = pd.DataFrame(index=df.index)
    for c in cols:
        v = pd.to_numeric(df[c], errors="coerce") if c in df.columns else pd.Series(np.nan, index=df.index)
        X[c] = v
        X[f"{c}__miss"] = v.isna().astype(float)
    return X


def _pairs(df: pd.DataFrame, label: str, rng: np.random.Generator):
    """Pairs within a COHORT, with each drug-cohort response counted once.

    Two corrections over the first implementation:

    1. Balance by cohort, not cohort/window. Grouping by ["unit", "window"]
       gave a cohort measured in both the early and late windows twice the
       influence of one measured in a single window, which is a property of
       LINCS timepoint coverage and not of the biology being ranked.

    2. Count each repeated drug-cohort response once. obs_sel is defined per
       (unit, entity) and carries no window term, so a drug present in both
       windows contributes the SAME measured outcome twice. Both rows are kept
       - their feature vectors genuinely differ, and early and late predictions
       stay separate downstream - but each row is downweighted by its
       multiplicity so the aggregate training weight of a drug-cohort response
       equals that of a drug seen once.

    Cohort weights then sum to 1 each, so no cohort dominates.
    """
    out_i, out_j, out_w = [], [], []
    for _u, d in df.groupby("unit", sort=True):
        d = d.dropna(subset=[label])
        if len(d) < 2:
            continue
        mult = d.groupby("chemical_entity_id")["chemical_entity_id"].transform("size")
        rw = (1.0 / mult).to_numpy()
        idx = d.index.to_numpy()
        y = d[label].to_numpy()
        ent = d["chemical_entity_id"].to_numpy()
        ii, jj = np.triu_indices(len(idx), k=1)
        # drop pairs of unequal label AND distinct entity: the same drug in two
        # windows is one response, never a training comparison against itself
        keep = (y[ii] != y[jj]) & (ent[ii] != ent[jj])
        if not keep.any():
            continue
        a, b = idx[ii[keep]], idx[jj[keep]]
        ya, yb = y[ii[keep]], y[jj[keep]]
        pw = rw[ii[keep]] * rw[jj[keep]]
        swap = yb > ya
        a2 = np.where(swap, b, a)
        b2 = np.where(swap, a, b)
        tot = pw.sum()
        if tot <= 0:
            continue
        out_i.append(a2)
        out_j.append(b2)
        out_w.append(pw / tot)   # each cohort contributes total weight 1
    if not out_i:
        return np.array([]), np.array([]), np.array([])
    return np.concatenate(out_i), np.concatenate(out_j), np.concatenate(out_w)


def _fit_logit(D: np.ndarray, w: np.ndarray, C: float, iters: int = 400) -> np.ndarray:
    """L2 logistic on pair differences with all-positive labels (y=1).

    Equivalent to maximizing sum w*log(sigmoid(beta.D)) - ||beta||^2/(2C).
    Newton steps with a small ridge for conditioning.
    """
    n, p = D.shape
    beta = np.zeros(p)
    for _ in range(iters):
        z = D @ beta
        s = 1.0 / (1.0 + np.exp(-z))
        g = D.T @ (w * (1.0 - s)) - beta / C
        W = w * s * (1.0 - s)
        H = (D * W[:, None]).T @ D + np.eye(p) / C
        try:
            step = np.linalg.solve(H + 1e-8 * np.eye(p), g)
        except np.linalg.LinAlgError:
            break
        beta += step
        if np.max(np.abs(step)) < 1e-8:
            break
    return beta


def fit_fold(train: pd.DataFrame, label: str, cols: list[str],
             rng: np.random.Generator | None = None) -> dict:
    """Fit one outer fold. Returns a frozen, digestible model dict."""
    rng = rng or np.random.default_rng(SEED)
    # Drop blocks without enough training support; report them as evidence only.
    support = {c: int(pd.to_numeric(train[c], errors="coerce").notna().sum())
               if c in train.columns else 0 for c in cols}
    used = [c for c in cols if support[c] >= MIN_SUPPORT]
    dropped = [c for c in cols if support[c] < MIN_SUPPORT]

    X = _design(train, used)
    mu, sd = X.mean(), X.std().replace(0, 1.0)  # preprocessing fit inside the fold
    Xs = ((X - mu) / sd).fillna(0.0)

    i, j, w = _pairs(train, label, rng)
    if len(i) < MIN_PAIRS:
        return {"status": "insufficient", "n_pairs": int(len(i)), "columns": used,
                "dropped": dropped, "support": support}

    D = (Xs.loc[i].to_numpy() - Xs.loc[j].to_numpy())
    # inner grouped selection over C, grouped by parent
    parents = train.loc[i, "parent"].to_numpy()
    uniq = np.unique(parents)
    best, best_C = -np.inf, C_GRID[0]
    for C in C_GRID:
        accs = []
        for p in uniq:
            tr, te = parents != p, parents == p
            if tr.sum() < MIN_PAIRS or te.sum() < 5:
                continue
            b = _fit_logit(D[tr], w[tr], C)
            accs.append(float(np.average((D[te] @ b) > 0, weights=w[te])))
        score = float(np.mean(accs)) if accs else -np.inf
        if score > best:
            best, best_C = score, C
    beta = _fit_logit(D, w, best_C)

    model = {"status": "ok", "columns": used, "dropped": dropped, "support": support,
             "C": best_C, "inner_acc": best, "n_pairs": int(len(i)),
             "mu": mu.to_dict(), "sd": sd.to_dict(),
             "beta": dict(zip(Xs.columns, beta.tolist()))}
    model["digest"] = hashlib.sha256(
        json.dumps({k: model[k] for k in ("columns", "C", "beta", "mu", "sd")},
                   sort_keys=True, default=float).encode()).hexdigest()[:16]
    return model


def score(model: dict, df: pd.DataFrame) -> np.ndarray:
    """Apply a frozen fold model. Deterministic: identical table -> identical scores."""
    if model.get("status") != "ok":
        return np.full(len(df), np.nan)
    X = _design(df, model["columns"])
    mu = pd.Series(model["mu"]); sd = pd.Series(model["sd"])
    X = X.reindex(columns=mu.index)
    Xs = ((X - mu) / sd).fillna(0.0)
    beta = pd.Series(model["beta"]).reindex(Xs.columns).fillna(0.0).to_numpy()
    return Xs.to_numpy() @ beta

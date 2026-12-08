#!/usr/bin/env python
"""Build the blinded GDSC outcome tables for the BioNeMo top-ten pilot.

Implements pilot section 2. PRISM is excluded at file open (prism_guard).

Outcome per (unit, chemical entity):
  obs_sel  weighted mean, over the unit's in-key screened lines, of the drug's
           sensitivity z-scored against a reference set of screened lines that
           EXCLUDES every evaluation line of the unit's parent cancer
           (leave-one-parent-out reference moments, pilot 2.3).
  obs_raw  weighted mean sensitivity (1 - AUC) over the same lines.
Coverage rule (pilot 2.2, matching scripts/79k): at least MIN_LINES=2 measured
in-key lines and at least MIN_WCOV=0.25 of the unit's in-key weight on screened
lines, else the label is unknown.

Entities, not pert_ids, are the unit of evaluation: technical duplicates are
collapsed within screen and entity/line before weighting.

Writes (outputs/):
  entity_labels_gdsc2.tsv   per unit x entity evaluation labels (BLINDED)
  entity_labels_gdsc1.tsv   per unit x entity development labels
  window_evaluability.tsv   per unit x window measurable counts + evaluability
  coverage_summary.json     aggregate counts released to the team
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import prism_guard  # noqa: E402

prism_guard.install()
prism_guard.selftest()

ROOT = Path(__file__).resolve().parents[3]
STUDY = Path(__file__).resolve().parent
OUT = STUDY / "outputs"
RES = ROOT / "results"
SENS = ROOT / "data/processed/sensitivity"

MIN_LINES, MIN_WCOV = 2, 0.25
MIN_TOPTEN = 10  # a list needs MORE than ten measured entities to discriminate


def load_units():
    """Candidate rows, with chemical entity and parent cancer attached."""
    r = pd.read_csv(ROOT / "validation_run/outputs/ranked_rows_with_admet.tsv", sep="\t",
                    low_memory=False)
    g = pd.read_csv(RES / "lincs/drug_reversal_split_v2_tf.tsv", sep="\t",
                    low_memory=False, usecols=["group_id"])
    s = pd.read_csv(RES / "lincs/stratum_reversal_split_v2_tf.tsv", sep="\t",
                    low_memory=False, usecols=["stratum", "parent_group"])
    pm = {x: x for x in g.group_id.unique()}
    pm.update(dict(s.drop_duplicates("stratum")[["stratum", "parent_group"]].values))
    r["parent"] = r.unit.map(pm)
    assert r.parent.notna().all(), sorted(set(r.unit[r.parent.isna()]))
    return r


def load_weights():
    gw = pd.read_csv(RES / "celligner/disease_line_weights_long.tsv", sep="\t")
    sw = pd.read_csv(RES / "celligner/stratum_line_weights_long_v2.tsv", sep="\t")
    W = {u: d.set_index("ModelID").weight for u, d in gw[gw.in_key].groupby("group_id")}
    W.update({u: d.set_index("ModelID").weight for u, d in sw[sw.in_key].groupby("stratum")})
    return W


def build(ds: str, rows: pd.DataFrame, W: dict,
          hold_lines: frozenset = frozenset(),
          keep_units: set | None = None) -> pd.DataFrame:
    """Per unit x entity labels for one screen, with LOPO reference moments.

    hold_lines: cell lines of the held-out block, removed from the reference
    mean and SD so a fold's TRAINING labels carry no information from the
    lines it will be scored on. Without this the z-scores that define every
    training label were centred using the held-out block's own cells, which
    leaks the test block into training through mu and sd even when no test row
    is in the training set.
    """
    X = pd.read_csv(SENS / f"{ds}.tsv.gz", sep="\t", index_col=0)
    X = X[~X.index.duplicated(keep="first")]  # collapse technical duplicates
    ent = (rows.drop_duplicates("pert_id").set_index("pert_id").chemical_entity_id)

    # Evaluation lines of each parent: any line with positive in-key weight in
    # any unit belonging to that parent.
    parent_units = rows.drop_duplicates("unit").set_index("unit").parent.to_dict()
    parent_lines: dict[str, set] = {}
    for u, p in parent_units.items():
        if u in W:
            parent_lines.setdefault(p, set()).update(W[u][W[u] > 0].index)

    out = []
    for u, p in parent_units.items():
        if u not in W:
            continue
        if keep_units is not None and u not in keep_units:
            continue
        w = W[u].reindex(X.columns).fillna(0.0)
        if w.sum() <= 0:
            continue
        # Reference set: screened lines outside this parent's evaluation lines.
        excl = set(parent_lines.get(p, set())) | set(hold_lines)
        ref = [c for c in X.columns if c not in excl]
        if len(ref) < 20:
            continue
        mu = X[ref].mean(1)
        sd = X[ref].std(1).replace(0, np.nan)  # zero-variance -> unknown
        Z = X.sub(mu, axis=0).div(sd, axis=0)

        wv = w.values
        m = X.notna().values
        den = m @ wv
        nl = m.astype(int) @ (wv > 0).astype(int)
        raw = np.nan_to_num(X.values) @ wv / np.where(den > 0, den, np.nan)
        sel = np.nan_to_num(np.where(np.isnan(Z.values), 0.0, Z.values)) @ wv / np.where(den > 0, den, np.nan)
        # a drug whose z is undefined everywhere it is measured is unknown
        zok = (~np.isnan(Z.values) & m).astype(int) @ (wv > 0).astype(int)
        ok = (nl >= MIN_LINES) & (den >= MIN_WCOV * wv.sum()) & (zok >= MIN_LINES)

        d = pd.DataFrame({
            "unit": u, "parent": p, "dataset": ds, "pert_id": X.index,
            "obs_raw": np.where(ok, raw, np.nan), "obs_sel": np.where(ok, sel, np.nan),
            "n_lines": nl, "wcov": den / max(wv.sum(), 1e-12),
            "n_ref_lines": len(ref),
        }).dropna(subset=["obs_sel"])
        d["chemical_entity_id"] = d.pert_id.map(ent)
        d = d.dropna(subset=["chemical_entity_id"])
        if d.empty:
            continue
        # Collapse pert_id duplicates of one entity: coverage-weighted mean.
        agg = (d.groupby(["unit", "parent", "dataset", "chemical_entity_id"])
                 .apply(lambda x: pd.Series({
                     "obs_sel": np.average(x.obs_sel, weights=x.wcov),
                     "obs_raw": np.average(x.obs_raw, weights=x.wcov),
                     "n_lines": int(x.n_lines.max()),
                     "wcov": float(x.wcov.max()),
                     "n_pert_ids": len(x),
                     "pert_ids": "|".join(sorted(x.pert_id)),
                 }), include_groups=False)
                 .reset_index())
        out.append(agg)
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame()


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    rows = load_units()
    W = load_weights()

    lab2 = build("gdsc2", rows, W)
    lab1 = build("gdsc1", rows, W)
    lab2.to_csv(OUT / "entity_labels_gdsc2.tsv", sep="\t", index=False)
    lab1.to_csv(OUT / "entity_labels_gdsc1.tsv", sep="\t", index=False)

    # Evaluability per unit x window over the eligible candidate lists.
    meas2 = set(map(tuple, lab2[["unit", "chemical_entity_id"]].values))
    meas1 = set(map(tuple, lab1[["unit", "chemical_entity_id"]].values))
    cand = rows.drop_duplicates(["unit", "window", "chemical_entity_id"]).copy()
    cand["m2"] = [(u, e) in meas2 for u, e in zip(cand.unit, cand.chemical_entity_id)]
    cand["m1"] = [(u, e) in meas1 for u, e in zip(cand.unit, cand.chemical_entity_id)]
    wv = (cand.groupby(["unit", "parent", "window"])
              .agg(n_entities=("chemical_entity_id", "nunique"),
                   n_measured_gdsc2=("m2", "sum"), n_measured_gdsc1=("m1", "sum"))
              .reset_index())
    wv["topten_evaluable"] = wv.n_measured_gdsc2 > MIN_TOPTEN
    wv["ordering_evaluable"] = wv.n_measured_gdsc2 >= 3
    wv = wv.sort_values(["parent", "unit", "window"])
    wv.to_csv(OUT / "window_evaluability.tsv", sep="\t", index=False)

    ev = wv[wv.topten_evaluable]
    summary = {
        "min_lines": MIN_LINES, "min_wcov": MIN_WCOV,
        "candidate_rows": int(len(rows)),
        "entities": int(rows.chemical_entity_id.nunique()),
        "nonempty_cohort_windows": int(len(wv)),
        "gdsc2_measured_entities": int(lab2.chemical_entity_id.nunique()),
        "gdsc1_measured_entities": int(lab1.chemical_entity_id.nunique()),
        "topten_evaluable_windows": int(len(ev)),
        "topten_evaluable_parents": int(ev.parent.nunique()),
        "ordering_only_windows": int((wv.ordering_evaluable & ~wv.topten_evaluable).sum()),
        "unevaluable_windows": int((~wv.ordering_evaluable).sum()),
        "evaluable_parents": sorted(ev.parent.unique()),
    }
    (OUT / "coverage_summary.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))
    print()
    print(wv.to_string(index=False))


if __name__ == "__main__":
    main()

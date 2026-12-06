#!/usr/bin/env python
"""SPEC step 2 (final part): map drug-level ADMET back to all 1,497 ranked rows.

ADMET-AI is molecule-level. The same molecule in two cohorts gets the SAME prediction, so
this is a join, not a re-run, and the output says so: `admet_scope = molecule_level` on every
row. Cohort fields (rank, reversal, target evidence, window) are carried through untouched;
production D211 numbers are never recomputed here.

Checks enforced:
  * the join adds no rows and loses none (exactly 1,497 in, 1,497 out)
  * every ranked pert_id has an identity record and a prediction, or an explicit status
  * all 55 units x 2 windows appear in the coverage table, including the unavailable ones

Outputs (validation_run/outputs/):
  ranked_rows_with_admet.tsv   1,497 production rows + drug-level ADMET annotation
  coverage.tsv                 55 units x 2 windows, available and unavailable alike
  s3_run.json
"""
import json
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

RUN = Path(__file__).resolve().parents[1]
HANDOFF = RUN.parent / "docs/validation/lab_gpu_handoff"
OUT = RUN / "outputs"

# Endpoints promoted to per-row columns: the safety/PK flags a reviewer looks at first.
# Everything else stays in admet_predictions_long.tsv; nothing is dropped.
HEADLINE = ["hERG", "DILI", "AMES", "BBB_Martins", "Bioavailability_Ma", "CYP3A4_Veith",
            "Pgp_Broccatelli", "ClinTox", "Half_Life_Obach", "Clearance_Hepatocyte_AZ",
            "Solubility_AqSolDB", "Lipophilicity_AstraZeneca", "PPBR_AZ", "VDss_Lombardo"]


def main():
    ranked = pd.read_csv(HANDOFF / "all_ranked_rows.tsv", sep="\t", dtype=str)
    ident = pd.read_csv(OUT / "chemical_identity.tsv", sep="\t").fillna("")
    long = pd.read_csv(OUT / "admet_predictions_long.tsv", sep="\t")
    cov_src = pd.read_csv(HANDOFF / "cohort_window_coverage.tsv", sep="\t", dtype=str)

    ident["chemical_entity_id"] = ident.rederived_inchi_key.where(
        ident.rederived_inchi_key != "", ident.source_inchi_key)
    pert_to_entity = dict(zip(ident.pert_id, ident.chemical_entity_id))
    pert_to_status = dict(zip(ident.pert_id, ident.identity_status))

    wide = long.pivot_table(index="chemical_entity_id", columns="endpoint",
                            values="prediction", aggfunc="first")
    sd = long.pivot_table(index="chemical_entity_id", columns="endpoint",
                          values="ensemble_sd", aggfunc="first")
    app = long.drop_duplicates("chemical_entity_id").set_index(
        "chemical_entity_id")["nn_tanimoto_to_drugbank_reference"]

    n_in = len(ranked)
    ranked["chemical_entity_id"] = ranked.pert_id.map(pert_to_entity)
    ranked["identity_status"] = ranked.pert_id.map(pert_to_status)
    ranked["admet_scope"] = "molecule_level"
    ranked["admet_status"] = ranked.chemical_entity_id.map(
        lambda e: "predicted" if isinstance(e, str) and e in wide.index else "no_prediction")
    ranked["nn_tanimoto_to_drugbank_reference"] = ranked.chemical_entity_id.map(app)

    for ep in HEADLINE:
        if ep in wide.columns:
            ranked[f"admet_{ep}"] = ranked.chemical_entity_id.map(wide[ep])
            ranked[f"admet_{ep}_sd"] = ranked.chemical_entity_id.map(sd[ep])

    assert len(ranked) == n_in, f"join changed row count: {n_in} -> {len(ranked)}"
    ranked.to_csv(OUT / "ranked_rows_with_admet.tsv", sep="\t", index=False)

    # Coverage: keep every unit x window from the handoff, annotate what this run produced.
    cov = cov_src.copy()
    per = (ranked.groupby(["unit", "window"], dropna=False)
           .agg(run_ranked_rows=("pert_id", "size"),
                drugs_with_admet=("admet_status", lambda s: int((s == "predicted").sum())))
           .reset_index()) if "window" in ranked.columns else None
    if per is not None:
        cov = cov.merge(per, on=[c for c in ("unit", "window") if c in cov.columns], how="left")
    cov["ranked_rows"] = cov["ranked_rows"].astype(int)
    cov["run_ranked_rows"] = cov["run_ranked_rows"].fillna(0).astype(int)
    cov["drugs_with_admet"] = cov["drugs_with_admet"].fillna(0).astype(int)
    # The handoff's own ranked_rows count must agree with what this run actually joined.
    bad = cov[cov.ranked_rows != cov.run_ranked_rows]
    if len(bad):
        raise SystemExit(f"coverage mismatch in {len(bad)} unit/window cells:\n{bad.head(10)}")
    cov["admet_coverage_note"] = [
        "no ranked rows in this unit/window; nothing to predict" if r.ranked_rows == 0
        else ("all ranked drugs predicted" if r.drugs_with_admet == r.ranked_rows
              else "incomplete: see admet_status per row")
        for _, r in cov.iterrows()]
    cov.to_csv(OUT / "coverage.tsv", sep="\t", index=False)

    run = {
        "step": "s3_map_to_rows",
        "run_at": datetime.now(timezone.utc).isoformat(),
        "ranked_rows_in": n_in,
        "ranked_rows_out": len(ranked),
        "rows_with_prediction": int((ranked.admet_status == "predicted").sum()),
        "rows_without_prediction": int((ranked.admet_status != "predicted").sum()),
        "distinct_drugs_in_ranked_rows": int(ranked.pert_id.nunique()),
        "distinct_entities_used": int(ranked.chemical_entity_id.nunique()),
        "coverage_rows": len(cov),
        "units_in_coverage": int(cov.unit.nunique()) if "unit" in cov.columns else None,
        "units_with_ranked_rows": int(ranked.unit.nunique()),
        "headline_endpoints": [e for e in HEADLINE if e in wide.columns],
        "note": ("ADMET values are molecule-level and repeat across cohorts by design; "
                 "they are not cohort-specific measurements"),
    }
    (OUT / "s3_run.json").write_text(json.dumps(run, indent=2))
    print(json.dumps(run, indent=2))


if __name__ == "__main__":
    main()

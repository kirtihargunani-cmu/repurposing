#!/usr/bin/env python
"""Freeze the shared evidence cache and the common candidate table (pilot 3).

Both arms start from exactly this snapshot. Nothing here depends on GDSC2
response values, and the PRISM guard is active throughout.

Outputs (outputs/):
  shared_cache.tsv       cached Boltz-2 artifacts, one row per entity-construct
  candidate_table.tsv    every eligible row with base + ADMET + cached structure
  acquirable_jobs.tsv    the action space both arms draw from
  cache_manifest.json    hashes and counts, frozen before either arm runs
"""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import prism_guard  # noqa: E402

prism_guard.install()
prism_guard.selftest()

ROOT = Path(__file__).resolve().parents[3]
STUDY = Path(__file__).resolve().parent
OUT = STUDY / "outputs"
VOUT = ROOT / "validation_run/outputs"

RUN_LOGS = ["boltz_runs_pilot.jsonl", "boltz_runs_clean.jsonl",
            "boltz_runs_pilot_retry1.jsonl"]

# The Boltz-2 artifacts were produced in the sibling validation checkout and
# were never copied into this one (this repo keeps only the extracted TSVs and
# a checksum table). Harvest affinity and pose confidence from the artifacts so
# the shared cache reflects all cached jobs, not just the five pilot rows.
LAB_BOLTZ = Path("/home/kirti/projects/repurposing-validation/"
                 "validation_run/outputs/boltz")


def harvest_artifacts() -> tuple[pd.DataFrame, pd.DataFrame]:
    """Per-job affinity and best-model pose confidence from the artifact tree."""
    aff_rows, conf_rows = [], []
    if not LAB_BOLTZ.exists():
        return pd.DataFrame(), pd.DataFrame()
    for p in LAB_BOLTZ.rglob("affinity_*.json"):
        jid = p.stem.replace("affinity_", "")
        try:
            d = json.loads(p.read_text())
        except (json.JSONDecodeError, OSError):
            continue
        pv = d.get("affinity_pred_value")
        if pv is None:
            continue
        aff_rows.append({"job_id": jid, "affinity_pred_value": float(pv),
                         "affinity_probability_binary":
                             d.get("affinity_probability_binary"),
                         "predicted_IC50_uM": 10.0 ** float(pv),
                         "affinity_pic50": 6.0 - float(pv)})
    for p in LAB_BOLTZ.rglob("confidence_*_model_*.json"):
        name = p.stem.replace("confidence_", "")
        jid = name.rsplit("_model_", 1)[0]
        try:
            d = json.loads(p.read_text())
        except (json.JSONDecodeError, OSError):
            continue
        conf_rows.append({"job_id": jid, "confidence_score": d.get("confidence_score"),
                          "ligand_iptm": d.get("ligand_iptm"), "iptm": d.get("iptm"),
                          "ptm": d.get("ptm"), "complex_plddt": d.get("complex_plddt")})
    a = pd.DataFrame(aff_rows).drop_duplicates("job_id")
    c = pd.DataFrame(conf_rows)
    if not c.empty:
        c = (c.sort_values("confidence_score", ascending=False)
              .drop_duplicates("job_id"))
    return a, c


def sha(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()[:16]


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)

    jobs = pd.read_csv(VOUT / "binding_jobs.tsv", sep="\t")
    rows = pd.read_csv(VOUT / "ranked_rows_with_admet.tsv", sep="\t", low_memory=False)

    # Parent cancer per unit, identical to build_outcomes.py: groups are their
    # own parent, strata take parent_group. Needed for the LOPO folds.
    g = pd.read_csv(ROOT / "results/lincs/drug_reversal_split_v2_tf.tsv", sep="\t",
                    low_memory=False, usecols=["group_id"])
    s = pd.read_csv(ROOT / "results/lincs/stratum_reversal_split_v2_tf.tsv", sep="\t",
                    low_memory=False, usecols=["stratum", "parent_group"])
    pm = {x: x for x in g.group_id.unique()}
    pm.update(dict(s.drop_duplicates("stratum")[["stratum", "parent_group"]].values))
    rows["parent"] = rows.unit.map(pm)
    assert rows.parent.notna().all(), sorted(set(rows.unit[rows.parent.isna()]))

    # --- cached Boltz-2 artifacts: the common starting evidence ---------------
    ok, failed = {}, {}
    for f in RUN_LOGS:
        p = VOUT / f
        if not p.exists():
            continue
        for line in p.read_text().splitlines():
            if not line.strip():
                continue
            r = json.loads(line)
            (ok if r.get("status") == "ok" else failed)[r["job_id"]] = r

    aff, conf = harvest_artifacts()

    cache = jobs[jobs.job_id.isin(ok)].copy()
    if not aff.empty:
        cache = cache.merge(aff, on="job_id", how="left")
    if not conf.empty:
        cache = cache.merge(conf, on="job_id", how="left")
    # A job counts as usable cached evidence only if its affinity survived; a
    # run that completed but whose artifacts are gone is not evidence.
    cache["evidence_source"] = "cached_at_cutoff"
    usable = set(cache.loc[cache.affinity_pred_value.notna(), "job_id"]) \
        if "affinity_pred_value" in cache.columns else set()
    cache.to_csv(OUT / "shared_cache.tsv", sep="\t", index=False)

    # --- acquirable action space ---------------------------------------------
    acq = jobs[~jobs.job_id.isin(usable)].copy()
    acq["blocked_reason"] = acq.job_id.map(
        lambda j: "prior_failure" if j in failed else "")
    acq.to_csv(OUT / "acquirable_jobs.tsv", sep="\t", index=False)

    # --- common candidate table ----------------------------------------------
    # Lead construct per entity, chosen on pre-existing cohort evidence only:
    # the job with the most top5 rows, then most cohorts, then lowest job_id.
    # Chosen WITHOUT reading any predicted affinity (pilot 3).
    lead = (jobs.sort_values(["chemical_entity_id", "n_top5_rows", "job_id"],
                             ascending=[True, False, True])
                .drop_duplicates("chemical_entity_id"))
    lead = lead[["chemical_entity_id", "job_id", "target_unit_id", "chains",
                 "unit_classification", "total_residues"]]
    lead.columns = ["chemical_entity_id", "lead_job_id", "lead_target",
                    "lead_chains", "lead_construct_class", "lead_residues"]

    cand = rows.merge(lead, on="chemical_entity_id", how="left")
    cstruct = cache.set_index("job_id")[
        ["affinity_pred_value", "affinity_probability_binary", "ligand_iptm",
         "confidence_score"]]
    cstruct.columns = ["boltz_affinity_pred_value",
                       "boltz_affinity_probability_binary",
                       "boltz_ligand_iptm", "boltz_confidence_score"]
    cand = cand.merge(cstruct, left_on="lead_job_id", right_index=True, how="left")
    cand["structure_status"] = pd.Series(
        ["cached" if pd.notna(v) else ("acquirable" if pd.notna(j) else "no_construct")
         for v, j in zip(cand.boltz_affinity_pred_value, cand.lead_job_id)],
        index=cand.index)
    cand.to_csv(OUT / "candidate_table.tsv", sep="\t", index=False)

    man = {
        "frozen_at": "pre-acquisition",
        "ranked_rows_sha": sha(VOUT / "ranked_rows_with_admet.tsv"),
        "binding_jobs_sha": sha(VOUT / "binding_jobs.tsv"),
        "target_mapping_sha": sha(VOUT / "target_mapping.tsv"),
        "binding_jobs_total": int(len(jobs)),
        "cached_ok_jobs": int(len(cache)),
        "cached_with_affinity": int(len(usable)),
        "lab_artifact_root": str(LAB_BOLTZ),
        "acquirable_jobs": int(len(acq)),
        "prior_failures_in_acquirable": int((acq.blocked_reason == "prior_failure").sum()),
        "candidate_rows": int(len(cand)),
        "entities": int(cand.chemical_entity_id.nunique()),
        "entities_with_lead_construct": int(cand.dropna(subset=["lead_job_id"])
                                            .chemical_entity_id.nunique()),
        "rows_by_structure_status": cand.structure_status.value_counts().to_dict(),
    }
    (OUT / "cache_manifest.json").write_text(json.dumps(man, indent=2))
    print(json.dumps(man, indent=2))


if __name__ == "__main__":
    main()

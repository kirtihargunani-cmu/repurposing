#!/usr/bin/env python
"""SPEC step 6: run manifest.

Records every artifact this validation run depends on, with size and sha256, splitting them into
what is committed to git and what stays on the lab machine. Large artifacts (raw Deep-PK payloads,
Boltz-2 structure outputs, the TDC molecule table, downloaded PDB entries) are deliberately NOT
committed; this manifest is how they stay verifiable from the repository.

Paths are recorded relative to the repository root where they are inside it, and as absolute lab
paths where they are not.
"""
import csv
import hashlib
import json
import os
from pathlib import Path

RUN = Path(__file__).resolve().parents[1]
REPO = RUN.parent
SCRATCH = Path("/tmp/claude-1014/s/097404743524/scratchpad")

# (group, path, committed?)
TARGETS = [
    # --- committed: compact tables and scripts ---
    ("table", RUN / "outputs" / "endpoint_crosswalk.tsv", True),
    ("table", RUN / "outputs" / "admet_three_way_metrics.tsv", True),
    ("table", RUN / "outputs" / "admet_paired_bootstrap.tsv", True),
    ("table", RUN / "outputs" / "admet_endpoint_decisions.tsv", True),
    ("table", RUN / "outputs" / "bapulm_pilot_affinity.tsv", True),
    ("table", RUN / "outputs" / "bapulm_affinity_comparison.tsv", True),
    ("table", RUN / "outputs" / "bapulm_within_target_ranking.tsv", True),
    ("assay_map", RUN / "outputs" / "affinity_reference" / "affinity_reference.json", True),
    ("table", RUN / "outputs" / "training_overlap_audit.tsv", True),
    ("table", RUN / "outputs" / "deeppk_output_sanity.tsv", True),
    ("table", RUN / "outputs" / "ames_focus.tsv", True),
    ("audit", RUN / "outputs" / "s19_overlap_audit.json", True),
    ("audit", RUN / "outputs" / "s20_ames_focus.json", True),
    ("audit", RUN / "outputs" / "s21_output_sanity.json", True),
    ("table", RUN / "outputs" / "call_audit_deeppk_alignment.tsv", True),
    ("table", RUN / "outputs" / "call_audit_units_polarity.tsv", True),
    ("table", RUN / "outputs" / "call_audit_smiles_consistency.tsv", True),
    ("table", RUN / "outputs" / "call_audit_split_leakage.tsv", True),
    ("audit", RUN / "outputs" / "s23_call_audit.json", True),
    ("table", RUN / "outputs" / "applicability_domain.tsv", True),
    ("table", RUN / "outputs" / "applicability_domain_compounds.tsv", True),
    ("audit", RUN / "outputs" / "s24_applicability_domain.json", True),
    ("report", RUN / "outputs" / "html" / "validation_report.html", True),
    # --- tier 1 follow-up analyses ---
    ("table", RUN / "outputs" / "domain_conditioned_accuracy.tsv", True),
    ("table", RUN / "outputs" / "decision_metrics_at_threshold.tsv", True),
    ("table", RUN / "outputs" / "decision_curve.tsv", True),
    ("table", RUN / "outputs" / "gate_impact_on_candidates.tsv", True),
    ("table", RUN / "outputs" / "calibration_metrics.tsv", True),
    ("table", RUN / "outputs" / "reliability_bins.tsv", True),
    ("table", RUN / "outputs" / "calibrated_gate_meaning.tsv", True),
    ("table", RUN / "outputs" / "bapulm_concordance_index.tsv", True),
    ("table", RUN / "outputs" / "posebusters_checks.tsv", True),
    ("table", RUN / "outputs" / "split_sensitivity.tsv", True),
    ("audit", RUN / "outputs" / "s26_domain_conditioned.json", True),
    ("audit", RUN / "outputs" / "s27_decision_metrics.json", True),
    ("audit", RUN / "outputs" / "s28_calibration.json", True),
    ("audit", RUN / "outputs" / "s29_bapulm_ci.json", True),
    ("audit", RUN / "outputs" / "s30_posebusters.json", True),
    ("audit", RUN / "outputs" / "s31_split_sensitivity.json", True),
    # Tier 2: do the ranking and the ADMET comparison survive their own nulls?
    ("table", RUN / "outputs" / "ranking_null_filter.tsv", True),
    ("table", RUN / "outputs" / "ranking_null_axis_agreement.tsv", True),
    ("table", RUN / "outputs" / "ranking_null_specificity.tsv", True),
    ("table", RUN / "outputs" / "ranking_null_toplist.tsv", True),
    ("table", RUN / "outputs" / "known_use_enrichment.tsv", True),
    ("table", RUN / "outputs" / "known_use_enrichment_by_unit.tsv", True),
    ("table", RUN / "outputs" / "network_proximity.tsv", True),
    ("table", RUN / "outputs" / "network_proximity_by_unit.tsv", True),
    ("table", RUN / "outputs" / "deeppk_training_overlap.tsv", True),
    ("table", RUN / "outputs" / "deeppk_clean_subset_metrics.tsv", True),
    ("audit", RUN / "outputs" / "s32_ranking_nulls.json", True),
    ("audit", RUN / "outputs" / "s33_known_use_enrichment.json", True),
    ("audit", RUN / "outputs" / "s34_network_proximity.json", True),
    ("audit", RUN / "outputs" / "s35_deeppk_overlap.json", True),
    # s36 is a PARTIAL survey: the ChEMBL half is incomplete after a service outage (see §9.5).
    ("table", RUN / "outputs" / "reference_set_worklist.tsv", True),
    ("audit", RUN / "outputs" / "s36_reference_worklist.json", True),
    ("cache", RUN / "outputs" / "s36_target_cache.jsonl", True),
    ("table", RUN / "outputs" / "boltz_pose_validation.tsv", True),
    ("table", RUN / "outputs" / "boltz_pilot_affinity.tsv", True),
    ("table", RUN / "outputs" / "boltz_pilot_pose_confidence.tsv", True),
    ("table", RUN / "outputs" / "boltz_pilot_artifact_checksums.tsv", True),
    ("table", RUN / "outputs" / "target_mapping.tsv", True),
    ("audit", RUN / "outputs" / "deeppk_parse_audit.json", True),
    ("audit", RUN / "outputs" / "s15_notes.json", True),
    ("audit", RUN / "outputs" / "s17_decisions.json", True),
    ("production", RUN / "outputs" / "ranked_rows_with_admet.tsv", True),
    # --- lab-only: bulk artifacts ---
    ("lab_only", RUN / "outputs" / "deeppk_predictions_long.tsv", False),
    ("lab_only", RUN / "outputs" / "minimol" / "molecules_tdc.tsv", False),
    # The MiniMol arm's own inputs. These were previously unchecksummed, which left the only
    # fully-provenanced arm the least verifiable one: minimol_features.npz is what s19 and s31
    # read, and measured_values_from_tdc.tsv is the ground truth every metric is scored against.
    ("lab_only", RUN / "outputs" / "minimol" / "minimol_features.npz", False),
    ("lab_only", RUN / "outputs" / "minimol" / "measured_values_from_tdc.tsv", False),
    ("lab_only", RUN / "outputs" / "minimol" / "molecules_compounds.tsv", False),
    ("audit", RUN / "outputs" / "minimol" / "s9_features.json", False),
    # Boltz clean-subset run record (s5 --clean-only / s6).
    ("audit", RUN / "outputs" / "boltz_runs_clean.jsonl", False),
    ("audit", RUN / "outputs" / "s5_inputs_all.json", False),
    ("audit", RUN / "outputs" / "s5_inputs_clean.json", False),
    ("lab_only", SCRATCH / "admetai" / "tdc_test_admetai.csv", False),
]


def sha256(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def rel(p):
    try:
        return str(p.relative_to(REPO))
    except ValueError:
        return str(p)


def main():
    rows = []
    for group, p, committed in TARGETS:
        if not p.exists():
            rows.append(dict(group=group, path=rel(p), committed=str(committed).lower(),
                             exists="no", bytes="NA", sha256="NA", n_lines="NA"))
            continue
        n = sum(1 for _ in p.open("rb")) if p.suffix in (".tsv", ".csv") else "NA"
        rows.append(dict(group=group, path=rel(p), committed=str(committed).lower(), exists="yes",
                         bytes=str(p.stat().st_size), sha256=sha256(p), n_lines=str(n)))

    # Deep-PK raw payload cache: one row per batch, kept on the lab machine only.
    cache = RUN / "outputs" / "deeppk"
    for d in sorted(cache.glob("*/")):
        st = d / "state.json"
        raw = d / "result.raw.json"
        if not st.exists():
            continue
        s = json.loads(st.read_text())
        rows.append(dict(
            group="deeppk_batch", path=rel(raw), committed="false",
            exists="yes" if raw.exists() else "no",
            bytes=str(raw.stat().st_size) if raw.exists() else "NA",
            sha256=sha256(raw) if raw.exists() else "NA",
            n_lines=f"job_id={s.get('job_id','NA')};status={s.get('status')};"
                    f"n_molecules={s.get('n_molecules','NA')}"))

    # Boltz-2 run directories, lab-only.
    bz = RUN / "outputs" / "boltz"
    for d in sorted(p for p in bz.glob("*") if p.is_dir()):
        tot = sum(f.stat().st_size for f in d.rglob("*") if f.is_file())
        nf = sum(1 for f in d.rglob("*") if f.is_file())
        rows.append(dict(group="boltz_run", path=rel(d), committed="false", exists="yes",
                         bytes=str(tot), sha256="see boltz_pilot_artifact_checksums.tsv",
                         n_lines=f"{nf} files"))

    out = RUN / "outputs" / "run_manifest.tsv"
    cols = ["group", "path", "committed", "exists", "bytes", "n_lines", "sha256"]
    with out.open("w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(r[c] for c in cols) + "\n")
    print(f"wrote {out} ({len(rows)} artifacts)")
    miss = [r["path"] for r in rows if r["exists"] == "no"]
    if miss:
        print("MISSING:", *miss, sep="\n  ")


if __name__ == "__main__":
    main()

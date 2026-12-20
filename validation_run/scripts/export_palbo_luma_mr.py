#!/usr/bin/env python3
"""Export one condition's BRCA_LUMA VIPER scores for the palbociclib KEGG explorer.

From the lab checkout (Python 3 standard library):
  python validation_run/scripts/export_palbo_luma_mr.py --output palbo_luma_activity.json
If downloaded from the map, run it from the repo root or pass --repo PATH.
"""
import argparse
import csv
import json
import math
from pathlib import Path
import struct


def table(path):
    with path.open(encoding="utf-8", newline="") as src:
        return list(csv.DictReader(src, delimiter="\t"))


def export(root):
    cohort, network = "BRCA-LumA", "BRCA_LUMA"
    drug, cell, dose, hours = "BRD-K51313569", "ACH-000019", 0.5, 6
    mapped = [r["net"] for r in table(root / "config/group_networks.tsv") if r["group_id"] == cohort]
    if mapped != [network]:
        raise ValueError("Expected exactly one BRCA-LumA mapping to BRCA_LUMA")
    proc = root / "data/processed/lincs"
    index = table(proc / "drug_condition_profiles_index.tsv")
    candidates = [(i,r) for i,r in enumerate(index)
                  if r["pert_id"] == drug and r["ModelID"] == cell
                  and float(r["pert_dose"]) == dose and float(r["pert_time"]) == hours]
    if len(candidates) != 1:
        raise ValueError(f"Expected one matching palbociclib/MCF7/0.5 uM/6 h row, found {len(candidates)}")
    i, row = candidates[0]
    arm = proc / "drug_viper_specific_v2_tf_cond"
    regs = (arm / f"{network}.regulators.txt").read_text().split()
    if not regs or len(regs) != len(set(regs)):
        raise ValueError("Missing or duplicate matrix regulator labels")
    matrix = arm / f"{network}.f32"
    stride = len(regs) * 4
    if matrix.stat().st_size != len(index) * stride:
        raise ValueError("Matrix size disagrees with its regulator and condition axes")
    with matrix.open("rb") as src:
        src.seek(i * stride)
        values = struct.unpack(f"<{len(regs)}f", src.read(stride))
    scores = {g:v for g,v in zip(regs,values) if math.isfinite(v)}
    generic = row["generic_removed"].strip().lower()
    if not scores or int(row["n_sig"]) < 1 or generic not in ("true", "false"):
        raise ValueError("Incomplete activity or condition metadata")
    return dict(schema="repurposing/palbo-luma-mr/v1", cohort=cohort, network=network,
                pert_id=drug, model_id=cell, dose_uM=dose, hours=hours, arm=arm.name,
                n_sig=int(row["n_sig"]), generic_removed=(generic == "true"), scores=scores)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--repo", type=Path, default=Path.cwd())
    ap.add_argument("--output", type=Path, default=Path("palbo_luma_activity.json"))
    opts = ap.parse_args()
    try:
        result = export(opts.repo)
        opts.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    except (OSError, ValueError, KeyError, struct.error) as err:
        ap.exit(1, f"Activity export failed: {err}\n")
    print(f"Wrote {len(result['scores'])} regulator scores to {opts.output}")

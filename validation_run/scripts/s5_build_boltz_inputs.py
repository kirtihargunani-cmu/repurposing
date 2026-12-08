#!/usr/bin/env python
"""SPEC step 4a: write one Boltz-2 YAML per ready binding job.

Inputs are generated from the VERIFIED sequences and SMILES resolved in steps 1 and 3 -
never from a display name. Protein chains come from the reviewed UniProt entries recorded in
target_mapping.tsv (full-length canonical sequence); the ligand is the exact isomeric SMILES
whose InChIKey was re-derived and checked against the LINCS source key.

The affinity head is requested for the ligand chain, as the spec's schema does.

Usage:
  python s5_build_boltz_inputs.py            # all ready jobs
  python s5_build_boltz_inputs.py --pilot    # only the pilot set, spanning job sizes
"""
import argparse
import json
from pathlib import Path

import pandas as pd

RUN = Path(__file__).resolve().parents[1]
OUT = RUN / "outputs"
INP = RUN / "inputs/boltz"

# Pilot: a small soluble enzyme, two kinase-domain-bearing jobs, a heterodimeric complex and
# the largest membrane system, so runtime and VRAM are measured across the real size range.
PILOT_CHAINS = ["PNP", "BRAF", "CDK4+CCND1", "ATP1A1+ATP1B1", "CACNA1C"]


def yaml_for(job, seqs):
    chains = job["chains"].split("+")
    lines = ["version: 1", "sequences:"]
    ids = []
    for i, c in enumerate(chains):
        cid = chr(ord("A") + i)
        ids.append(cid)
        lines += ["  - protein:", f"      id: {cid}", f"      sequence: {seqs[c]}"]
    lig = chr(ord("A") + len(chains))
    lines += ["  - ligand:", f"      id: {lig}", f"      smiles: '{job['ligand_smiles']}'"]
    lines += ["properties:", "  - affinity:", f"      binder: {lig}"]
    return "\n".join(lines) + "\n"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pilot", action="store_true")
    ap.add_argument("--clean-only", action="store_true",
                    help="only jobs whose drug carries no liability flag in any top-five row")
    ap.add_argument("--name", default=None, help="output subdirectory name")
    a = ap.parse_args()

    jobs = pd.read_csv(OUT / "binding_jobs.tsv", sep="\t").fillna("")
    mp = pd.read_csv(OUT / "target_mapping.tsv", sep="\t").fillna("")
    seqs = dict(zip(mp.gene, mp.sequence))

    ready = jobs[jobs.status == "ready"].copy()
    if a.pilot:
        ready = ready[ready.chains.isin(PILOT_CHAINS)].drop_duplicates("chains")
    if a.clean_only:
        # "Clean" = the drug trips none of the four liability flags in ANY of its top-five rows.
        # This is a RUN-ORDER convenience, not a scope change: the flagged jobs stay in
        # binding_jobs.tsv and are still to be run. The flags are uncalibrated model scores and
        # are not a reason to delete a registered job.
        rows = pd.read_csv(OUT / "ranked_rows_with_admet.tsv", sep="\t")
        rows["gr"] = pd.to_numeric(rows.gene_rank, errors="coerce")
        t = rows[rows.gr <= 5].copy()
        FL = {"DILI": 0.9, "AMES": 0.8, "ClinTox": 0.7, "hERG": 0.9}
        t["liab"] = sum((t["admet_" + e] > v).astype(int) for e, v in FL.items())
        worst = t.groupby("pert_id").liab.max()
        ready = ready[ready.pert_id.map(worst).fillna(0) == 0]
    sub = INP / (a.name or ("pilot" if a.pilot else "all"))
    sub.mkdir(parents=True, exist_ok=True)
    for f in sub.glob("*.yaml"):
        f.unlink()

    written = []
    for _, j in ready.iterrows():
        missing = [c for c in j.chains.split("+") if not seqs.get(c)]
        if missing or not j.ligand_smiles:
            continue
        p = sub / f"{j.job_id}.yaml"
        p.write_text(yaml_for(j, seqs))
        written.append({"job_id": j.job_id, "file": str(p.relative_to(RUN)),
                        "chains": j.chains, "cmap_name": j.cmap_name,
                        "total_residues": int(j.total_residues)})

    (OUT / f"s5_inputs_{sub.name}.json").write_text(
        json.dumps({"n": len(written), "dir": str(sub.relative_to(RUN)), "jobs": written}, indent=2))
    print(f"wrote {len(written)} yaml files to {sub}")
    for w in sorted(written, key=lambda x: x["total_residues"]):
        print(f"  {w['job_id']}  {w['chains']:20} {w['cmap_name']:16} {w['total_residues']:>5} aa")


if __name__ == "__main__":
    main()

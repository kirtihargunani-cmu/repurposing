#!/usr/bin/env python
"""SPEC step 4c: recover Boltz-2 pilot affinity and pose-confidence results from disk.

Reads the pilot job manifest and every pilot run log, locates each job's output directory,
and writes two tables under validation_run/outputs/:

  boltz_pilot_affinity.tsv        one row per pilot job (including failed/partial jobs)
  boltz_pilot_pose_confidence.tsv one row per recovered structure (model)

Units: boltz 2.2.1 METADATA states affinity_pred_value is log10(IC50) with IC50 in uM, so
predicted_IC50_uM = 10 ** affinity_pred_value. The script asserts the installed version so
the conversion cannot be applied silently to a release that changed the convention.

Nothing is inferred: a value absent from a JSON is written as "NA", never as 0.

Usage:  python s8_extract_boltz_pilot.py
"""
import json
import re
from pathlib import Path

RUN = Path(__file__).resolve().parents[1]
OUT = RUN / "outputs"
NA = "NA"

# Run logs that make up the pilot history, oldest first. Each is one attempt of the whole set.
# The two early attempts died before writing any prediction artifact; they are carried here so
# the recovered rows can name the attempt that actually supplied them.
ATTEMPT_LOGS = [
    ("pilot_a1_gpu0", OUT / "boltz_runs_pilot.failed_gpu0.jsonl"),
    ("pilot_a2_nokernel", OUT / "boltz_runs_pilot.failed_nokernel.jsonl"),
    ("pilot_a3", OUT / "boltz_runs_pilot.jsonl"),
    ("pilot_retry1", OUT / "boltz_runs_pilot_retry1.jsonl"),
]

EXPECTED_SAMPLES = 3  # --diffusion_samples 3 in s6_run_boltz.py


def check_units():
    meta = Path("/home/kirti/miniforge3/envs/boltz2/lib/python3.11/site-packages"
                "/boltz-2.2.1.dist-info/METADATA")
    if not meta.exists():
        raise SystemExit("boltz 2.2.1 dist-info not found; verify affinity units before trusting "
                         "predicted_IC50_uM")
    txt = meta.read_text(errors="replace")
    if "log10(IC50)" not in txt or "`μM`" not in txt.replace("μM", "μM"):
        raise SystemExit("installed boltz METADATA no longer states log10(IC50) in uM")
    return "boltz 2.2.1: affinity_pred_value = log10(IC50), IC50 in uM"


def fnum(d, k):
    v = d.get(k)
    return f"{v:.6g}" if isinstance(v, (int, float)) else NA


def ic50(d, k):
    v = d.get(k)
    return f"{10 ** v:.6g}" if isinstance(v, (int, float)) else NA


def main():
    units = check_units()
    manifest = json.loads((OUT / "s5_inputs_pilot.json").read_text())
    jobs = {j["job_id"]: j for j in manifest["jobs"]}

    # Latest record per job across attempts, plus the full attempt history.
    history, latest = {}, {}
    for label, path in ATTEMPT_LOGS:
        if not path.exists():
            continue
        for line in path.read_text().splitlines():
            if not line.strip():
                continue
            rec = json.loads(line)
            jid = rec["job_id"]
            if jid not in jobs:
                continue
            history.setdefault(jid, []).append((label, rec))
            latest[jid] = (label, rec)

    aff_rows, pose_rows, notes = [], [], []

    for jid, job in sorted(jobs.items(), key=lambda kv: -kv[1]["total_residues"]):
        drug, chains = job["cmap_name"], job["chains"]
        genes = chains.split("+")
        attempt, rec = latest.get(jid, (NA, {}))
        status = rec.get("status", "not_run")
        pdir = None
        if rec.get("out_dir"):
            pdir = RUN / rec["out_dir"] / f"boltz_results_{jid}" / "predictions" / jid

        # ---- affinity (job level) ----
        aff_file = pdir / f"affinity_{jid}.json" if pdir else None
        row = dict(drug=drug, target_chains=chains, job_id=jid, attempt=attempt,
                   status=status, n_residues=job["total_residues"])
        if aff_file and aff_file.exists():
            a = json.loads(aff_file.read_text())
            row.update(
                affinity_pred_value=fnum(a, "affinity_pred_value"),
                predicted_IC50_uM=ic50(a, "affinity_pred_value"),
                affinity_probability_binary=fnum(a, "affinity_probability_binary"),
                affinity_pred_value1=fnum(a, "affinity_pred_value1"),
                predicted_IC50_uM_1=ic50(a, "affinity_pred_value1"),
                affinity_probability_binary1=fnum(a, "affinity_probability_binary1"),
                affinity_pred_value2=fnum(a, "affinity_pred_value2"),
                predicted_IC50_uM_2=ic50(a, "affinity_pred_value2"),
                affinity_probability_binary2=fnum(a, "affinity_probability_binary2"),
                source_file=str(aff_file.relative_to(RUN)),
            )
        else:
            for k in ("affinity_pred_value", "predicted_IC50_uM", "affinity_probability_binary",
                      "affinity_pred_value1", "predicted_IC50_uM_1", "affinity_probability_binary1",
                      "affinity_pred_value2", "predicted_IC50_uM_2", "affinity_probability_binary2",
                      "source_file"):
                row[k] = NA
            notes.append(f"{jid} ({drug}-{chains}): affinity JSON missing "
                         f"({aff_file if aff_file else 'no out_dir recorded'})")
        aff_rows.append(row)

        # ---- pose confidence (one row per recovered model) ----
        confs = sorted(pdir.glob(f"confidence_{jid}_model_*.json")) if pdir else []
        found = []
        for cf in confs:
            m = re.search(r"_model_(\d+)\.json$", cf.name)
            model_id = m.group(1)
            c = json.loads(cf.read_text())
            cif = pdir / f"{jid}_model_{model_id}.cif"
            found.append(model_id)

            # Chain-index mapping comes from the processed record, not from assumption.
            recj = RUN / rec["out_dir"] / f"boltz_results_{jid}" / "processed" / "records" / f"{jid}.json"
            lig_idx, cmap = None, {}
            if recj.exists():
                rj = json.loads(recj.read_text())
                lig_idx = str((rj.get("affinity") or {}).get("chain_id"))
                cmap = {str(i): ch.get("chain_name") for i, ch in enumerate(rj["chains"])}

            pci = c.get("pair_chains_iptm") or {}
            prow = dict(
                job_id=jid, drug=drug, target_chains=chains, attempt=attempt, model_id=model_id,
                confidence_score=fnum(c, "confidence_score"),
                ligand_iptm=fnum(c, "ligand_iptm"), iptm=fnum(c, "iptm"),
                protein_iptm=fnum(c, "protein_iptm"), ptm=fnum(c, "ptm"),
                complex_plddt=fnum(c, "complex_plddt"),
                complex_iplddt=fnum(c, "complex_iplddt"),
                ligand_chain_index=lig_idx if lig_idx is not None else NA,
                chain_index_map=";".join(f"{i}={n}" for i, n in sorted(cmap.items())) or NA,
            )
            # pair_chains_iptm is ASYMMETRIC. ligand_iptm matches the ligand ROW,
            # pci[ligand][protein], so that direction is reported as the ligand->protein value
            # and the transpose is kept alongside it rather than averaged away.
            for n, gene in enumerate(genes):
                fwd = rev = NA
                if lig_idx is not None and lig_idx in pci and str(n) in pci[lig_idx]:
                    fwd = f"{pci[lig_idx][str(n)]:.6g}"
                if lig_idx is not None and str(n) in pci and lig_idx in pci[str(n)]:
                    rev = f"{pci[str(n)][lig_idx]:.6g}"
                prow[f"lig_to_{gene}_iptm"] = fwd
                prow[f"{gene}_to_lig_iptm"] = rev
            prow["structure_file"] = cif.name if cif.exists() else NA
            prow["confidence_file"] = cf.name
            prow["source_dir"] = str(pdir.relative_to(RUN))
            if not cif.exists():
                notes.append(f"{jid} model_{model_id}: confidence JSON present but structure "
                             f"{cif.name} missing")
            pose_rows.append(prow)

        n = len(found)
        for r in aff_rows:
            if r["job_id"] == jid:
                r["poses_recovered"] = n
                r["poses_expected"] = EXPECTED_SAMPLES
        if n != EXPECTED_SAMPLES:
            notes.append(f"{jid} ({drug}-{chains}): recovered {n}/{EXPECTED_SAMPLES} structure "
                         f"samples" + (f"; models found: {','.join(found)}" if found else
                                       "; predictions directory is empty"))

    write_tsv(OUT / "boltz_pilot_affinity.tsv", aff_rows)
    write_tsv(OUT / "boltz_pilot_pose_confidence.tsv", pose_rows)

    summary = {"units": units, "expected_samples_per_job": EXPECTED_SAMPLES,
               "jobs": len(aff_rows), "pose_rows": len(pose_rows),
               "attempts_seen": {j: [a for a, _ in h] for j, h in history.items()},
               "gaps": notes}
    (OUT / "s8_extract.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


def write_tsv(path, rows):
    if not rows:
        path.write_text("")
        return
    cols = []
    for r in rows:
        for k in r:
            if k not in cols:
                cols.append(k)
    with path.open("w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(str(r.get(c, NA)) for c in cols) + "\n")
    print(f"wrote {path.name}: {len(rows)} rows x {len(cols)} cols")


if __name__ == "__main__":
    main()

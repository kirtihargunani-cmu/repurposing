"""Prepare the ranked D211 Boltz-2 comparison and collect compatible completed jobs."""

import argparse
import csv
import hashlib
import json
import math
import re
import statistics
import sys
from collections import Counter, defaultdict
from importlib import import_module
from pathlib import Path

import pandas as pd

RUN = Path(__file__).resolve().parents[1]
OUTPUT = RUN / "outputs"
sys.path.insert(0, str(RUN / "scripts"))
yaml_for = import_module("s5_build_boltz_inputs").yaml_for
SETTINGS = import_module("s6_run_boltz").SETTINGS
SAMPLES = SETTINGS["diffusion_samples"]


def digest(value):
    return hashlib.sha256(value.encode()).hexdigest()


def read(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write(path, fields, rows):
    tmp = path.with_suffix(".tmp")
    with tmp.open("w") as handle:
        writer = csv.DictWriter(
            handle, fields, delimiter="\t", lineterminator="\n", extrasaction="ignore"
        )
        writer.writeheader()
        writer.writerows(rows)
    tmp.replace(path)


def index(rows, key):
    data = {r[key]: r for r in rows}
    if len(rows) != len(data):
        raise ValueError(f"Duplicate {key}")
    return data


def name_ok(value):
    if not re.fullmatch(r"[a-zA-Z0-9_-]+", value):
        raise ValueError(f"Invalid set name {value!r}")
    return value


def tail_size(n_ranked):
    return 10 if n_ranked >= 20 else 5


def select():
    data = pd.read_csv(
        OUTPUT / "ranked_rows_with_admet.tsv", sep="\t", keep_default_na=False
    )
    group = ["unit", "window"]
    if data.duplicated(group + ["chemical_entity_id"]).any():
        raise ValueError(
            "Multiple source rows for one chemical entity within a window; review before selecting"
        )
    if not data.eligible.astype(str).str.lower().eq("true").all():
        raise ValueError("Unexpected ineligible row")
    data["gene_rank"] = pd.to_numeric(data.gene_rank, errors="raise")
    data["bottom_rank"] = (
        data.groupby(group).gene_rank.rank(ascending=False, method="min").astype(int)
    )
    data["n_ranked"] = data.groupby(group).gene_rank.transform("size")
    data["tail_size"] = data["n_ranked"].map(tail_size)
    top, bottom = data.gene_rank.le(data.tail_size), data.bottom_rank.le(data.tail_size)
    selected = data[top | bottom].copy()
    selected["arm"] = [
        "both" if t and b else "top" if t else "bottom"
        for t, b in zip(top[top | bottom], bottom[top | bottom])
    ]
    selected["target_unit_id"] = [
        digest(f"{p}\t{g}")[:16]
        for p, g in zip(selected.pert_id, selected.layered_genes)
    ]
    return selected.sort_values(group + ["gene_rank", "pert_id"]).to_dict("records")


def keep_result(results, key, record):
    if key not in results or (
        results[key]["status"] != "scored" and record["status"] == "scored"
    ):
        results[key] = record


def local_results(lab, sets):
    # Only explicitly nominated sets with the same model provenance should be passed.
    results = {}
    for name in sets:
        name_ok(name)
        log = lab / "outputs" / f"boltz_runs_{name}.jsonl"
        if not log.is_file():
            print(f"No run log for {name}; no scores imported", file=sys.stderr)
            continue
        attempts = [
            json.loads(row) for row in log.read_text().splitlines() if row.strip()
        ]
        last = {row["job_id"]: row for row in attempts}
        for jid, row in last.items():
            if row.get("settings") != SETTINGS:
                continue
            input_hash = None
            try:
                yml = lab / row["yaml"]
                input_hash = hashlib.sha256(yml.read_bytes()).hexdigest()
                if row.get("status") != "ok":
                    keep_result(
                        results,
                        input_hash,
                        {
                            "status": "failed_attempt",
                            "result_source": f"{name}/{jid}",
                            "failure_detail": str(
                                row.get("error_tail") or row.get("status") or "unknown"
                            )
                            .strip()
                            .rsplit("\n", 1)[-1][:400],
                        },
                    )
                    continue
                pred = lab / row["out_dir"] / f"boltz_results_{jid}/predictions/{jid}"
                aff = json.loads((pred / f"affinity_{jid}.json").read_text())
                poses = []
                for i in range(SAMPLES):
                    struct = pred / f"{jid}_model_{i}.cif"
                    if struct.stat().st_size == 0:
                        raise ValueError(f"Empty {struct.name}")
                    c = json.loads(
                        (pred / f"confidence_{jid}_model_{i}.json").read_text()
                    )
                    poses.append(
                        (float(c["confidence_score"]), float(c["ligand_iptm"]))
                    )
                binder = float(aff["affinity_probability_binary"])
                log_ic50 = float(aff["affinity_pred_value"])
                if not all(
                    0 <= v <= 1 for v in [binder, *(v for pair in poses for v in pair)]
                ):
                    raise ValueError("Invalid probability or confidence")
                ic50 = 10**log_ic50
                if not math.isfinite(ic50) or ic50 <= 0:
                    raise ValueError("Invalid affinity")
                best = max(range(len(poses)), key=lambda i: poses[i][0])
                record = {
                    "status": "scored",
                    "result_source": f"{name}/{jid}",
                    "predicted_IC50_uM": ic50,
                    "binder_probability": binder,
                    "top_pose": best,
                    "ligand_iptm": poses[best][1],
                    "ligand_iptm_min": min(p[1] for p in poses),
                    "ligand_iptm_max": max(p[1] for p in poses),
                    "n_poses": len(poses),
                }
                keep_result(results, input_hash, record)
            except (OSError, ValueError, KeyError, OverflowError) as exc:
                if input_hash:
                    keep_result(
                        results,
                        input_hash,
                        {
                            "status": "incomplete_artifacts",
                            "result_source": f"{name}/{jid}",
                            "failure_detail": str(exc),
                        },
                    )
                print(f"Incomplete {name}/{jid}: {exc}", file=sys.stderr)
    return results


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=OUTPUT / "rank_extremes")
    p.add_argument(
        "--lab-run",
        type=Path,
        default=RUN,
        help="validation_run directory containing raw artifacts",
    )
    p.add_argument(
        "--reuse-set",
        action="append",
        default=[],
        help="Comparable lab set, in preferred order",
    )
    p.add_argument(
        "--reuse-log",
        type=Path,
        action="append",
        default=[],
        help="Comparable boltz_runs_SET.jsonl in another lab checkout",
    )
    p.add_argument("--reviews", type=Path, help="Completed copy of new_reviews.tsv")
    p.add_argument(
        "--sequence-map",
        type=Path,
        help="Additional sequences in target_mapping.tsv format",
    )
    p.add_argument(
        "--resolve-sequences",
        action="store_true",
        help="Resolve missing chains in completed reviews using the existing UniProt resolver",
    )
    p.add_argument(
        "--stage", help="Create a NEW, single-use input set for s6_run_boltz.py"
    )
    p.add_argument(
        "--retry-job",
        action="append",
        default=[],
        help="Explicitly restage a diagnosed failed job ID on suitable hardware",
    )
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    rows = select()
    units = {r["target_unit_id"]: r for r in rows}
    previous = index(read(OUTPUT / "target_unit_review.tsv"), "target_unit_id")
    originals = defaultdict(list)
    for job in read(OUTPUT / "binding_jobs.tsv"):
        originals[job["target_unit_id"]].append(job)
    identities = index(read(OUTPUT / "chemical_identity.tsv"), "pert_id")
    mapping = index(read(OUTPUT / "target_mapping.tsv"), "gene")
    extra_sequences = (
        index(read(args.sequence_map), "gene") if args.sequence_map else {}
    )
    for item in extra_sequences.values():
        gene = item["gene"]
        if (
            gene in mapping
            and mapping[gene]["sequence_sha256"] != item["sequence_sha256"]
        ):
            raise ValueError(f"Conflicting sequences for {gene}")
        mapping[gene] = item

    def entity_target(record):
        chem = identities[record["pert_id"]]
        return (
            chem["rederived_inchi_key"],
            chem["model_smiles"],
            record["layered_genes"],
        )

    prior_constructs = {entity_target(record): uid for uid, record in previous.items()}
    prior_units = {
        uid: prior_constructs.get(entity_target(row)) for uid, row in units.items()
    }
    suggested_by_genes = {}
    for uid, rec in previous.items():
        suggested_by_genes[rec["layered_genes"]] = ";".join(
            j["chains"] for j in originals[uid]
        )
    extra = index(read(args.reviews), "target_unit_id") if args.reviews else {}
    if extra.keys() - {
        uid for uid, prior_uid in prior_units.items() if prior_uid is None
    }:
        raise ValueError("Unknown or pre-reviewed target unit in new review file")

    if args.resolve_sequences:
        resolver = import_module("s4_resolve_targets")
        missing_genes = sorted(
            {
                g
                for r in extra.values()
                if r.get("decision") == "model"
                for cs in r["chain_sets"].split(";")
                for g in cs.strip().split("+")
                if g and g not in mapping
            }
        )
        obtained = [resolver.resolve_gene(g) for g in missing_genes]
        if obtained:
            extra_sequences.update(index(obtained, "gene"))
            write(
                args.out / "resolved_sequences.tsv",
                list(next(iter(mapping.values()))),
                extra_sequences.values(),
            )
            mapping.update(index(obtained, "gene"))

    # The archived pilot has committed, checksum-indexed results even outside the lab.
    prior = index(read(OUTPUT / "boltz_pilot_affinity.tsv"), "job_id")
    confidence = defaultdict(list)
    for rec in read(OUTPUT / "boltz_pilot_pose_confidence.tsv"):
        confidence[rec["job_id"]].append(rec)
    collected = local_results(args.lab_run, args.reuse_set)
    for log in args.reuse_log:
        match = re.fullmatch(r"boltz_runs_([a-zA-Z0-9_-]+)\.jsonl", log.name)
        if not match or log.parent.name != "outputs" or not log.is_file():
            raise ValueError(
                f"Expected an existing outputs/boltz_runs_SET.jsonl: {log}"
            )
        for key, value in local_results(log.parent.parent, [match[1]]).items():
            keep_result(collected, key, value)
    jobs, yamls, links, unit_status, review_rows = {}, {}, [], {}, []
    for uid, row in sorted(units.items()):
        name, pid, genes = row["cmap_name"], row["pert_id"], row["layered_genes"]
        base = {
            "target_unit_id": uid,
            "pert_id": pid,
            "cmap_name": name,
            "layered_genes": genes,
        }
        prior_uid = prior_units[uid]
        if prior_uid is not None:
            reviewed = previous[prior_uid]
            candidates = originals[prior_uid]
            status = reviewed["job_status"]
            reason = reviewed["rationale"]
            if prior_uid != uid:
                reason = (
                    f"Same verified ligand and target set as {prior_uid}. " + reason
                )
        else:
            review = extra.get(uid, {})
            decision = review.get("decision", "").strip()
            if decision not in ("", "model", "unsupported"):
                raise ValueError(f"Invalid decision on {uid}: {decision}")
            chains = review.get("chain_sets", "").strip()
            reason = review.get("rationale", "").strip()
            source = review.get("source", "").strip()
            if decision and (not reason or not source):
                raise ValueError(f"Missing rationale/source for {uid}")
            if decision == "model" and not chains:
                raise ValueError(f"Missing reviewed chain sets for {uid}")
            status = {
                "": "needs_target_review",
                "model": "jobs_built",
                "unsupported": "blocked_mechanism_not_representable",
            }[decision]
            template = suggested_by_genes.get(genes)
            suggested = (
                template
                if template is not None
                else (genes if "|" not in genes else "")
            )
            template_type = (
                "prior_target_set"
                if template is not None
                else "single_annotated_gene"
                if "|" not in genes
                else "review_assembly"
            )
            review_rows.append(
                dict(
                    **base,
                    template_type=template_type,
                    suggested_chain_sets=suggested,
                    decision=decision,
                    chain_sets=chains,
                    rationale=reason,
                    source=source,
                )
            )
            candidates = []
            for chainset in chains.split(";") if decision == "model" else []:
                cs = chainset.strip()
                if not cs or any(not g or g.strip() != g for g in cs.split("+")):
                    raise ValueError(f"Malformed chain set on {uid}: {cs!r}")
                candidates.append(
                    {
                        "job_id": digest(f"{uid}|{cs}")[:16],
                        "chains": cs,
                        "cofactor_caveat": reason,
                        "construct": "full_length_canonical",
                    }
                )
        unit_status[uid] = (status, reason)
        seen = set()
        for job in candidates:
            cs, jid = job["chains"], job["job_id"]
            if cs in seen:
                raise ValueError(f"Duplicate construct {uid} {cs}")
            seen.add(cs)
            chem = identities[pid]
            entity = row["chemical_entity_id"]
            if chem["rederived_inchi_key"] != entity or not chem["model_smiles"]:
                raise ValueError(f"Chemical identity mismatch for {pid}")
            chainlist = cs.split("+")
            missing = [
                g
                for g in chainlist
                if g not in mapping or mapping[g]["status"] != "resolved"
            ]
            key = f"missing:{entity}:{cs}"
            state = "needs_sequence"
            if not missing:
                entries = [mapping[g] for g in chainlist]
                if any(
                    digest(m["sequence"]) != m["sequence_sha256"]
                    or m["primary_gene"] != g
                    for g, m in zip(chainlist, entries)
                ):
                    raise ValueError(f"Unverified sequence in {cs}")
                seqs = {g: m["sequence"] for g, m in zip(chainlist, entries)}
                payload = yaml_for(
                    {"chains": cs, "ligand_smiles": chem["model_smiles"]}, seqs
                )
                key = digest(payload)
                if key not in yamls:
                    yamls[key] = payload
                state = "to_run"
            if key not in jobs:
                jobs[key] = {
                    "input_key": key,
                    "job_id": jid,
                    "cmap_name": name,
                    "chemical_entity_id": entity,
                    "chains": cs,
                    "missing_genes": "|".join(missing),
                    "status": state,
                    "total_residues": ""
                    if missing
                    else sum(len(seqs[g]) for g in chainlist),
                }
            result = jobs[key]
            if jid in prior and prior[jid]["status"] == "ok":
                a = prior[jid]
                poses = confidence[jid]
                if (
                    missing
                    or len(poses) != SAMPLES
                    or int(a["poses_recovered"]) != SAMPLES
                ):
                    raise ValueError(f"Inconsistent archived pilot: {jid}")
                top = max(poses, key=lambda z: float(z["confidence_score"]))
                result.update(
                    status="scored",
                    result_source=f"pilot/{jid}",
                    predicted_IC50_uM=float(a["predicted_IC50_uM"]),
                    binder_probability=float(a["affinity_probability_binary"]),
                    top_pose=top["model_id"],
                    ligand_iptm=float(top["ligand_iptm"]),
                    ligand_iptm_min=min(float(x["ligand_iptm"]) for x in poses),
                    ligand_iptm_max=max(float(x["ligand_iptm"]) for x in poses),
                    n_poses=len(poses),
                )
            elif key in collected and result["status"] != "scored":
                result.update(collected[key])
            elif jid == "0122ddfa3cc1b68a" and result["status"] == "to_run":
                result.update(
                    status="blocked_pilot_gpu_memory", result_source="pilot_retry1"
                )
            links.append(
                {
                    "target_unit_id": uid,
                    "input_key": key,
                    "source_job_id": jid,
                    "chains": cs,
                    "caveat": job.get("cofactor_caveat", ""),
                }
            )
    unit_jobs = defaultdict(list)
    for link in links:
        unit_jobs[link["target_unit_id"]].append(jobs[link["input_key"]])
    for r in rows:
        uid = r["target_unit_id"]
        status, reason = unit_status[uid]
        group = unit_jobs[uid]
        scored = [j for j in group if j["status"] == "scored"]
        r.update(
            review_status=status,
            review_note=reason,
            n_constructs=len(group),
            n_scored=len(scored),
        )
        # Keep an individual result per construct. Expose drug-row medians only for complete units.
        if scored and len(scored) == len(group):
            r["median_log10_IC50_uM"] = statistics.median(
                math.log10(j["predicted_IC50_uM"]) for j in scored
            )
            for f in ("binder_probability", "ligand_iptm"):
                r["median_" + f] = statistics.median(j[f] for j in scored)

    coverage = read(OUTPUT / "coverage.tsv")
    by_window = defaultdict(list)
    for r in rows:
        by_window[(r["unit"], r["window"])].append(r)
    for c in coverage:
        window = by_window[(c["unit"], c["window"])]
        arms = Counter(r["arm"] for r in window)
        c.update(
            top_only=arms["top"],
            bottom_only=arms["bottom"],
            both=arms["both"],
            selected=len(window),
            complete_unit_rows=sum("median_ligand_iptm" in r for r in window),
        )
        k = tail_size(int(c["ranked_rows"])) if window else 0
        c["tail_size"] = k
        disjoint = bool(k and arms["top"] == arms["bottom"] == k and not arms["both"])
        c["full_disjoint_groups"] = int(disjoint)
        for arm in ["top", "bottom", "both"]:
            c[arm + "_complete"] = sum(
                r["arm"] == arm and "median_ligand_iptm" in r for r in window
            )
        if disjoint and c["complete_unit_rows"] == 2 * k:
            for metric in (
                "median_log10_IC50_uM",
                "median_binder_probability",
                "median_ligand_iptm",
            ):
                medians = {
                    arm: statistics.median(r[metric] for r in window if r["arm"] == arm)
                    for arm in ("top", "bottom")
                }
                c["top_minus_bottom_" + metric] = medians["top"] - medians["bottom"]
    folder = args.out
    write(
        folder / "selected_rows.tsv",
        [
            "unit",
            "window",
            "n_ranked",
            "tail_size",
            "gene_rank",
            "bottom_rank",
            "arm",
            "pert_id",
            "cmap_name",
            "fda_ingredient",
            "chemical_entity_id",
            "layered_genes",
            "rev_gene",
            "target_unit_id",
            "review_status",
            "n_constructs",
            "n_scored",
            "median_log10_IC50_uM",
            "median_binder_probability",
            "median_ligand_iptm",
            "review_note",
        ],
        rows,
    )
    write(
        folder / "cohort_coverage.tsv",
        [
            "unit",
            "window",
            "ranked_rows",
            "selected",
            "top_only",
            "bottom_only",
            "both",
            "tail_size",
            "full_disjoint_groups",
            "complete_unit_rows",
            "top_complete",
            "bottom_complete",
            "both_complete",
            "top_minus_bottom_median_log10_IC50_uM",
            "top_minus_bottom_median_binder_probability",
            "top_minus_bottom_median_ligand_iptm",
        ],
        coverage,
    )
    write(
        folder / "new_reviews.tsv",
        [
            "target_unit_id",
            "pert_id",
            "cmap_name",
            "layered_genes",
            "template_type",
            "suggested_chain_sets",
            "decision",
            "chain_sets",
            "rationale",
            "source",
        ],
        review_rows,
    )
    write(
        folder / "construct_links.tsv",
        ["target_unit_id", "input_key", "source_job_id", "chains", "caveat"],
        links,
    )
    write(
        folder / "jobs.tsv",
        [
            "input_key",
            "job_id",
            "cmap_name",
            "chemical_entity_id",
            "chains",
            "total_residues",
            "missing_genes",
            "status",
            "result_source",
            "failure_detail",
            "predicted_IC50_uM",
            "binder_probability",
            "top_pose",
            "ligand_iptm",
            "ligand_iptm_min",
            "ligand_iptm_max",
            "n_poses",
        ],
        jobs.values(),
    )
    counts = {
        "selected_rows": len(rows),
        "chemical_entities": len({r["chemical_entity_id"] for r in rows}),
        "reviewed_or_pending_target_units": len(units),
        "unit_status": dict(Counter(v[0] for v in unit_status.values())),
        "job_status": dict(Counter(j["status"] for j in jobs.values())),
    }
    print(json.dumps(counts, indent=2))
    if args.stage:
        name = name_ok(args.stage)
        dst = RUN / "inputs" / "boltz" / name
        retryable = {
            "failed_attempt",
            "incomplete_artifacts",
            "blocked_pilot_gpu_memory",
        }
        eligible_retries = {
            j["job_id"] for j in jobs.values() if j["status"] in retryable
        }
        if set(args.retry_job) - eligible_retries:
            raise ValueError(
                "A requested retry does not match an identified failed or incomplete job"
            )
        queue = [
            j
            for j in jobs.values()
            if j["status"] == "to_run" or j["job_id"] in args.retry_job
        ]
        if not queue:
            print("No ready jobs to stage")
            return
        if (OUTPUT / f"boltz_runs_{name}.jsonl").exists() or (
            OUTPUT / "boltz" / name
        ).exists():
            raise FileExistsError("Use a fresh set name to preserve attempts")
        dst.mkdir(parents=True, exist_ok=False)
        for job in queue:
            (dst / (job["job_id"] + ".yaml")).write_text(yamls[job["input_key"]])
        (OUTPUT / f"s5_inputs_{name}.json").write_text(
            json.dumps({"jobs": queue}, indent=2) + "\n"
        )
        print(f"Staged {len(queue)} unique inputs for s6_run_boltz.py --set {name}")


if __name__ == "__main__":
    main()

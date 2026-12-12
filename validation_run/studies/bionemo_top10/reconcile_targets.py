"""Reconcile the original two pilot arms and optionally stage only missing jobs.

No model fitting, response labels, ranks from the fitted models, or GPU calls.
The evidence union measures inventory only. It is never given to either arm.
"""
from __future__ import annotations

import argparse
import json
from collections import defaultdict
import sys

import numpy as np
import pandas as pd

import cohort_targets as ct

sys.path.insert(0, str(ct.RUN / "scripts"))
from s5_build_boltz_inputs import yaml_for  # noqa: E402

PILOT = ct.HERE / "outputs"
TIERS = {"minimum": {"lead"}, "full": {"lead", "family"},
         "complex": {"complex"}, "all": {"lead", "family", "complex"}}


def usable(table, *, acquired=False):
    values = table[ct.SCORES].apply(pd.to_numeric, errors="coerce")
    ok = np.isfinite(values).all(axis=1)
    for col in ct.SCORES[1:]:
        ok &= values[col].between(0, 1)
    if acquired:
        ok &= table.status.eq("ok")
    return set(table.loc[ok, "job_id"])


def audit():
    legacy = ct.read(PILOT / "candidate_table.tsv")
    fixed, jobs = ct.current_inputs(PILOT)
    if not fixed[ct.KEY].equals(legacy[ct.KEY]):
        raise ValueError("Candidate identity or row order changed")
    lookup = {r.job_id: r for r in jobs.itertuples()}
    registered = set(ct.read(ct.VOUT / "binding_jobs.tsv").job_id)
    cached = usable(ct.read(PILOT / "shared_cache.tsv"))
    sets = {}
    for arm in ("fixed", "adaptive"):
        acquired = ct.read(PILOT / f"arm_{arm}" / "acquired_evidence.tsv")
        sets[arm] = cached | usable(acquired, acquired=True)
        if not sets[arm] <= registered:
            raise ValueError("Unrecognized historical job")
    inventory = set.union(*sets.values())
    signatures = {ct.signature(lookup[j]) for j in inventory}

    fields = ["unit", "window", "cmap_name", "pert_id", "chemical_entity_id",
              "layered_genes", "row_target_unit_id", "lead_job_id", "lead_chains",
              "matched_job_ids"]
    audit_rows = fixed[fields].fillna("").copy()
    audit_rows["old_job_id"] = legacy.lead_job_id
    audit_rows["old_chains"] = legacy.lead_chains
    for arm, present in sets.items():
        audit_rows["old_" + arm] = legacy.lead_job_id.isin(present)
        audit_rows["matched_" + arm] = fixed.lead_job_id.isin(present)
    scored = legacy.lead_job_id.isin(inventory)
    disjoint = pd.Series([ct.proteins(g).isdisjoint(c.split("+"))
                          for g, c in zip(legacy.layered_genes, legacy.lead_chains)])
    rules = ct.reviewed_units(ct.read(ct.VOUT / "binding_jobs.tsv"))
    valid = pd.Series([c in ct.expected(g, rules)
                       for g, c in zip(legacy.layered_genes, legacy.lead_chains)])
    audit_rows["scope"] = "unchanged"
    audit_rows.loc[~scored & legacy.lead_job_id.ne("") & ~valid, "scope"] = "unscored"
    audit_rows.loc[scored & ~valid & ~disjoint, "scope"] = "complex"
    audit_rows.loc[scored & disjoint, "scope"] = "original"
    repair = audit_rows[audit_rows.scope.isin(["original", "complex"])].copy()
    primary = repair[repair.scope == "original"]
    seqs = {g: ref.sequence for g, ref in ct.sequences().items()}
    links = defaultdict(list)
    for row in repair.itertuples():
        matches = row.matched_job_ids.split("|") if row.matched_job_ids else []
        expected = ct.expected(row.layered_genes, rules)
        if not matches or {lookup[j].chains for j in matches} != expected:
            raise ValueError(f"Unresolved target options for {row.cmap_name} {row.layered_genes}")
        if row.scope == "original" and len(expected) > 1 and any(
                "+" in lookup[j].chains for j in matches):
            raise ValueError("Review multi-assembly coverage separately")
        for jid in matches:
            job = lookup[jid]
            if job.chemical_entity_id != row.chemical_entity_id:
                raise ValueError("Cross-entity evidence")
            links[jid].append(row)

    work = []
    for jid, linked in links.items():
        job = lookup[jid]
        n_primary = sum(r.lead_job_id == jid for r in linked)
        scope = {r.scope for r in linked}
        tier = "complex" if scope == {"complex"} else ("lead" if n_primary else "family")
        yml = yaml_for(job._asdict(), seqs)
        work.append(dict(
            tier=tier, cmap_name=job.cmap_name, chains=job.chains,
            rows_linked=len(linked), primary_rows=n_primary,
            cohorts="|".join(sorted({r.unit for r in linked})),
            job_id=jid, chemical_entity_id=job.chemical_entity_id,
            source="registered" if jid in registered else "added",
            status="reuse" if ct.signature(job) in signatures else "pending",
            accessions=job.accessions, total_residues=job.total_residues,
            sequence_sha256=job.sequence_sha256, input_sha256=ct.digest(yml),
            construct=job.construct, caveat=job.cofactor_caveat))
    work = pd.DataFrame(work).sort_values(["cmap_name", "chains"]).reset_index(drop=True)
    if work.input_sha256.duplicated().any():
        raise ValueError("Duplicate physical inputs in run plan")
    core = work[work.tier != "complex"]
    pending = work[work.status == "pending"]
    single = primary[~primary.layered_genes.str.contains("|", regex=False)]
    summary = dict(
        pilot_commit="3f8d2a9e66da0936278051bf6114422fb9c4381f",
        candidates=len(fixed), scored_rows=int(scored.sum()), unique_completed_jobs=len(inventory),
        original_mismatches=len(primary),
        affected_entities=primary.chemical_entity_id.nunique(),
        affected_cohorts=primary.unit.nunique(),
        entity_cohort_pairs=len(primary.drop_duplicates(["chemical_entity_id", "unit"])),
        single_rows=len(single), single_jobs=single.lead_job_id.nunique(),
        family_rows=len(primary)-len(single), row_to_target_links=int(core.rows_linked.sum()),
        matching_completed_jobs=int((core.status == "reuse").sum()),
        registered_inputs=int((core.source == "registered").sum()),
        new_input_definitions=int((core.source == "added").sum()),
        extra_complex_rows=int((repair.scope == "complex").sum()),
        unscored_mismatches_outside_scope=int((audit_rows.scope == "unscored").sum()),
        additional_runs={name: int(pending.tier.isin(tiers).sum()) for name, tiers in TIERS.items()})
    return summary, audit_rows, work, lookup, seqs


def stage(plan, lookup, seqs, mode, run=ct.RUN):
    """Render one optional batch for s6. Never mix old YAMLs into a new batch."""
    name = "cohort_repair_" + mode
    dest = run / "inputs" / "boltz" / name
    meta = run / "outputs" / f"s5_inputs_{name}.json"
    tiers = {"family"} if mode == "family" else TIERS[mode]
    selected = plan[plan.tier.isin(tiers) & plan.status.eq("pending")]
    content, records = {}, []
    for row in selected.itertuples():
        job = lookup[row.job_id]
        yml = yaml_for(job._asdict(), seqs)
        if ct.digest(yml) != row.input_sha256:
            raise ValueError(f"Input changed for {row.job_id}")
        path = dest / f"{row.job_id}.yaml"
        content[path] = yml
        records.append(dict(job_id=row.job_id, file=str(path.relative_to(run)),
                            chains=row.chains, cmap_name=row.cmap_name,
                            input_sha256=row.input_sha256, total_residues=row.total_residues))
    if set(dest.glob("*.yaml")) - content.keys():
        raise ValueError(f"Unexpected existing inputs in {dest}")
    for path, yml in content.items():
        if path.exists() and path.read_text() != yml:
            raise ValueError(f"Refusing to overwrite different input {path}")
    dest.mkdir(parents=True, exist_ok=True)
    meta.parent.mkdir(parents=True, exist_ok=True)
    for path, yml in content.items():
        path.write_text(yml)
    meta.write_text(json.dumps(dict(n=len(records), dir=str(dest.relative_to(run)),
                                    jobs=records), indent=2) + "\n")
    return len(records)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=[*TIERS, "family"])
    args = parser.parse_args()
    summary, mapping, plan, lookup, seqs = audit()
    for stem, table in [("cohort_map", mapping), ("boltz_jobs", plan)]:
        table.to_csv(ct.REPAIR / f"{stem}.tsv", sep="\t", index=False)
    mapping[mapping.scope == "original"].to_csv(
        ct.REPAIR / "repairs_152.tsv", sep="\t", index=False)
    (ct.REPAIR / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))
    if args.stage:
        print("Inputs staged:", stage(plan, lookup, seqs, args.stage))


if __name__ == "__main__":
    main()

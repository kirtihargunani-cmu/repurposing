"""Match a structural job to the exact chemical entity and the row's target unit.

The original pilot used one construct per drug. This module has no access to
response labels or arm results. Lead selection depends only on the input
registry, target annotations and pre-existing top-five support.
"""
from collections import defaultdict
from hashlib import sha256
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
RUN = HERE.parents[1]
VOUT = RUN / "outputs"
REPAIR = HERE / "target_repair"
KEY = ["unit", "window", "chemical_entity_id"]
SCORES = ["affinity_pred_value", "affinity_probability_binary", "ligand_iptm",
          "confidence_score"]
LEAD = {"job_id": "lead_job_id", "target_unit_id": "lead_target",
        "chains": "lead_chains", "unit_classification": "lead_construct_class",
        "total_residues": "lead_residues"}


def working_output(pilot):
    """Keep new schedules, logs and predictions away from the locked study."""
    if (pilot / "predictions_locked.json").exists():
        return REPAIR / "rebuilt"
    return pilot


def read(path):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def digest(s):
    return sha256(s.encode()).hexdigest()


def sequences():
    base = read(VOUT / "target_mapping.tsv")
    base = base[(base.status == "resolved") & (base.primary_gene == base.gene)]
    extra = read(REPAIR / "extra_targets.tsv")
    mapping = {}
    for r in pd.concat([base, extra]).itertuples():
        if (not r.uniprot_accession or not r.sequence or len(r.sequence) != int(r.length)
                or digest(r.sequence) != r.sequence_sha256):
            raise ValueError(f"Invalid reference sequence for {r.gene}")
        if r.gene in mapping and mapping[r.gene].sequence_sha256 != r.sequence_sha256:
            raise ValueError(f"Conflicting reference sequences for {r.gene}")
        mapping[r.gene] = r
    return mapping


def proteins(annotation):
    return frozenset(str(annotation).split("|")) - {"", "nan"}


def reviewed_units(jobs):
    """Use the curated s4 assemblies, including their intentional exclusions."""
    units = read(VOUT / "target_unit_review.tsv")
    grouped = jobs.groupby("target_unit_id").chains.agg(set)
    complexes = defaultdict(set)
    families = {proteins("EGFR|ERBB2|ERBB3|ERBB4"), proteins("MAP2K1|MAP2K2")}
    blocked = set()
    for r in units.itertuples():
        genes = proteins(r.layered_genes)
        if r.classification == "physical_complex":
            complexes[genes].update(grouped.get(r.target_unit_id, set()))
        elif r.classification == "family_alternatives":
            families.add(genes)
        elif r.classification == "mechanism_unsupported":
            blocked.add(genes)
    return complexes, families, blocked


def expected(annotation, rules):
    """A family offers alternatives. An assembly requires an entire approved complex."""
    complexes, families, blocked = rules
    genes = proteins(annotation)
    if not genes or genes in blocked:
        return set()
    if genes in complexes:
        return complexes[genes]
    if len(genes) == 1 or genes in families:
        return genes
    return set()  # unreviewed multi-protein unit


def signature(job):
    return (job.chemical_entity_id, job.ligand_smiles, job.chains, job.construct,
            job.accessions, job.sequence_sha256)


def catalog(rows):
    """Add missing single-chain models only for identified pilot compounds.

    Physical complexes are taken verbatim from the registry. Never synthesize
    a single-chain substitute for an unsupported or unresolved assembly.
    """
    original = read(VOUT / "binding_jobs.tsv")
    rules = reviewed_units(original)
    refs = sequences()
    jobs = original[original.status == "ready"].copy()
    if jobs.job_id.duplicated().any():
        raise ValueError("Repeated binding job ID")
    ligands, by_pair = {}, {}
    for j in jobs.itertuples():
        if j.construct != "full_length_canonical":
            raise ValueError(f"Review new construct before mapping {j.job_id}")
        chains = [refs[c] for c in j.chains.split("+")]
        if ("+".join(c.sequence_sha256 for c in chains) != j.sequence_sha256
                or "+".join(c.uniprot_accession for c in chains) != j.accessions
                or not j.chemical_entity_id or not j.ligand_smiles):
            raise ValueError(f"Invalid registered input {j.job_id}")
        entity = j.chemical_entity_id
        if ligands.setdefault(entity, j.ligand_smiles) != j.ligand_smiles:
            raise ValueError(f"Conflicting ligand identity {entity}")
        if by_pair.setdefault((entity, j.chains), signature(j)) != signature(j):
            raise ValueError(f"Ambiguous construct for {entity} {j.chains}")

    requests = defaultdict(list)
    for r in rows.itertuples():
        ent = r.chemical_entity_id
        if ent not in ligands or r.identity_status != "exact_match":
            continue
        for chain in expected(r.layered_genes, rules):
            if (ent, chain) not in by_pair and chain in refs:
                requests[ent, chain].append(r)

    new = []
    for (ent, chain), sources in sorted(requests.items()):
        # One representative source unit for ID compatibility with s4.
        r = min(sources, key=lambda x: (len(proteins(x.layered_genes)), x.pert_id,
                                        x.layered_genes))
        unit_id = digest(f"{r.pert_id}\t{r.layered_genes}")[:16]
        ref = refs[chain]
        new.append(dict(
            job_id=digest(f"{unit_id}|{chain}")[:16], target_unit_id=unit_id,
            pert_id=r.pert_id, cmap_name=r.cmap_name, chemical_entity_id=ent,
            ligand_smiles=ligands[ent], chains=chain,
            unit_classification=("family_alternatives" if "|" in r.layered_genes
                                 else "single_protein"),
            accessions=ref.uniprot_accession, sequence_sha256=ref.sequence_sha256,
            total_residues=ref.length, construct="full_length_canonical",
            annotation_note="Added from cohort nomination. Mechanism unverified.",
            cofactor_caveat="Parent ligand and canonical sequence only. Check site state and cofactors.",
            status="ready", n_top5_rows=sum(float(x.gene_rank) <= 5 for x in sources),
            cohorts="|".join(sorted({x.unit for x in sources}))))
    if new:
        jobs = pd.concat([jobs, pd.DataFrame(new)], ignore_index=True)
    if jobs.job_id.duplicated().any():
        raise ValueError("Generated job ID collision")
    jobs["n_top5_rows"] = jobs.n_top5_rows.astype(int)
    jobs["total_residues"] = jobs.total_residues.astype(int)
    return jobs, rules


def index_jobs(jobs):
    """Keep one ID per identical physical input, with stable tiebreaks."""
    by_entity = defaultdict(dict)
    for j in jobs.sort_values(["n_top5_rows", "job_id"], ascending=[False, True]).itertuples():
        by_entity[j.chemical_entity_id].setdefault(j.chains, j)
    return by_entity


def assign(rows, jobs, rules, cache):
    if rows.duplicated(KEY).any():
        raise ValueError("Duplicate drug/cohort/window")
    by_entity = index_jobs(jobs)
    details = []
    for r in rows.itertuples():
        wanted = expected(r.layered_genes, rules)
        options = by_entity.get(r.chemical_entity_id, {})
        matches = [j for c, j in options.items() if c in wanted and r.identity_status == "exact_match"]
        lead = matches[0] if matches else None
        item = {col: getattr(lead, field, None) for field, col in LEAD.items()}
        item["matched_job_ids"] = "|".join(j.job_id for j in matches)
        item["row_target_unit_id"] = digest(f"{r.pert_id}\t{r.layered_genes}")[:16]
        details.append(item)

    # Never carry a score from the old representative over to a new target.
    out = rows.drop(columns=[c for c in rows if c.startswith(("lead_", "boltz_"))
                             or c in ("matched_job_ids", "row_target_unit_id",
                                      "structure_status")]).reset_index(drop=True)
    out = pd.concat([out, pd.DataFrame(details)], axis=1)
    registry = jobs.set_index("job_id", verify_integrity=True)
    for r in cache.itertuples():
        if r.job_id not in registry.index or signature(registry.loc[r.job_id]) != signature(r):
            raise ValueError(f"Cached input mismatch for {r.job_id}")
    evidence = cache.set_index("job_id", verify_integrity=True)
    for col in SCORES:
        out["boltz_" + col] = pd.to_numeric(out.lead_job_id.map(evidence[col]), errors="coerce")
    out["structure_status"] = "acquirable"
    out.loc[out.lead_job_id.isna(), "structure_status"] = "no_construct"
    out.loc[out.boltz_affinity_pred_value.notna(), "structure_status"] = "cached"
    return out


def current_inputs(directory):
    """Upgrade the checked-in pilot inputs in memory without changing the locked run."""
    rows = pd.read_csv(directory / "candidate_table.tsv", sep="\t", low_memory=False)
    cache = pd.read_csv(directory / "shared_cache.tsv", sep="\t")
    jobs, rules = catalog(rows)
    return assign(rows, jobs, rules, cache), jobs


def materialize(directory, dest):
    """Write a corrected pre-acquisition dataset to a separate working directory."""
    directory, dest = Path(directory), Path(dest)
    if directory.resolve() == dest.resolve() or (dest / "predictions_locked.json").exists():
        raise ValueError("Choose an output directory separate from the locked pilot")
    mapped, jobs = current_inputs(directory)
    cache = read(directory / "shared_cache.tsv")
    prior = read(directory / "acquirable_jobs.tsv").set_index("job_id")
    queue = jobs[~jobs.job_id.isin(cache.job_id)].copy()
    queue["blocked_reason"] = queue.job_id.map(prior.blocked_reason).fillna("")
    dest.mkdir(parents=True, exist_ok=True)
    for name, table in [("candidate_table", mapped), ("binding_jobs", jobs),
                        ("shared_cache", cache), ("acquirable_jobs", queue)]:
        table.to_csv(dest / (name + ".tsv"), sep="\t", index=False)
    return mapped, jobs

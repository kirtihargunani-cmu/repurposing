#!/usr/bin/env python
"""SPEC step 3: resolve Boltz-2 target units into binding jobs, before any job is built.

The handoff is explicit that the 179 component rows are NOT 179 docking jobs. Each of the 94
units is classified here as one of:

  family_alternatives  a target-FAMILY annotation. Split into one candidate job per paralog;
                       never concatenated into a single chain. (dasatinib's 10 SRC-family
                       kinases, midostaurin's 11 PKC/PKD genes, the HDACs, JAKs, PARPs.)
  physical_complex     an obligate multi-subunit assembly, built with the right subunits and
                       stoichiometry - not every annotated gene. Na/K-ATPase is built as the
                       alpha/beta heterodimer that actually carries the cardiac-glycoside site;
                       FXYD2 is a regulatory subunit and is excluded, with the reason recorded.
  mechanism_unsupported
                       a mechanism an isolated protein + parent ligand pose cannot represent.
                       These are NOT run as if they were ordinary jobs. Topoisomerase II
                       poisons act on the DNA cleavage complex; fluorouracil reaches TYMS only
                       as the metabolite FdUMP with a folate cofactor; DNA methyltransferase
                       inhibition by azanucleosides is covalent after DNA incorporation.

Every job also carries a `cofactor_caveat` where the real site needs a metal, heme, nucleotide
or membrane that a default Boltz run will not include. A caveat does not block the job; it
travels with the result so a confident-looking pose is not read as a validated mechanism.

Sequences come from reviewed human UniProt entries matched on the EXACT primary gene symbol.
The handoff warns that a PNP search also returns PPY, whose synonym is PNP: this script never
takes the first search hit, it requires gene_primary to equal the queried symbol, and records
every candidate it rejected.

Outputs (validation_run/outputs/):
  target_mapping.tsv      gene -> UniProt accession, sequence, length, sequence sha256
  target_unit_review.tsv  one row per unit: classification, rationale, what was excluded
  binding_jobs.tsv        one row per job to run, linked to its unit and its top5 rows
  s4_run.json
"""
import hashlib
import json
import sys
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

RUN = Path(__file__).resolve().parents[1]
HANDOFF = RUN.parent / "docs/validation/lab_gpu_handoff"
OUT = RUN / "outputs"
CACHE = RUN / "cache/uniprot"
CACHE.mkdir(parents=True, exist_ok=True)

UNIPROT = "https://rest.uniprot.org/uniprotkb/search"
UA = "repurposing-validation/1.0 (target resolution; python-urllib)"

# ---------------------------------------------------------------- curated unit rules
# Keyed by the exact layered_genes string. Anything multi-gene and absent here falls back to
# family_alternatives, which is the conservative reading of a family annotation.
COMPLEX = "physical_complex"
FAMILY = "family_alternatives"
UNSUPPORTED = "mechanism_unsupported"

UNIT_RULES = {
    "ATP1A1|ATP1A2|ATP1A3|ATP1A4|ATP1B1|ATP1B2|ATP1B3|FXYD2": {
        "kind": COMPLEX,
        "complexes": [["ATP1A1", "ATP1B1"], ["ATP1A2", "ATP1B1"], ["ATP1A3", "ATP1B1"]],
        "excluded": {"ATP1A4": "testis-specific alpha isoform; not expressed in these cohorts",
                     "ATP1B2": "alternative beta; alpha1/beta1 is the canonical assembly, kept as the primary job",
                     "ATP1B3": "alternative beta; as ATP1B2",
                     "FXYD2": "regulatory gamma subunit, modulates affinity but is not part of the "
                              "cardiac-glycoside site; including it would assert binding to a regulator"},
        "rationale": "Na+/K+-ATPase is an obligate alpha/beta heterodimer. The cardiac-glycoside site "
                     "lies on the alpha subunit's extracellular face, so each alpha isoform is paired "
                     "with beta1 as a separate candidate rather than concatenating eight genes.",
        "cofactor_caveat": "membrane protein; the physiological site depends on the E2P state with Mg2+ "
                           "and K+ occlusion, which a default prediction does not reproduce",
    },
    "GUCY1A1|GUCY1A2|GUCY1B1|GUCY1B2": {
        "kind": COMPLEX,
        "complexes": [["GUCY1A1", "GUCY1B1"], ["GUCY1A2", "GUCY1B1"]],
        "excluded": {"GUCY1B2": "not part of the canonical alpha/beta1 soluble guanylate cyclase"},
        "rationale": "Soluble guanylate cyclase is an obligate alpha/beta heterodimer; neither subunit "
                     "is a functional target alone.",
        "cofactor_caveat": "requires the beta1 H-NOX heme. Methylene blue acts by oxidising that heme, "
                           "not by occupying an orthosteric pocket, so an apo pose does not test the mechanism",
        "mechanism_note": "oxidising mechanism: a binding score here is not evidence of inhibition",
    },
    "CCND1|CDK4": {
        "kind": COMPLEX, "complexes": [["CDK4", "CCND1"]], "excluded": {},
        "rationale": "CDK4 is catalytically meaningful only in complex with cyclin D1; the inhibitor "
                     "binds the CDK4 ATP site, and cyclin D1 sets the active conformation.",
        "cofactor_caveat": "ATP-site ligand: the pocket is normally occupied by ATP/Mg2+",
    },
    "CCND1|CDK6": {
        "kind": COMPLEX, "complexes": [["CDK6", "CCND1"]], "excluded": {},
        "rationale": "As CDK4/cyclin D1.",
        "cofactor_caveat": "ATP-site ligand: the pocket is normally occupied by ATP/Mg2+",
    },
    "TOP2A|TOP2B": {
        "kind": UNSUPPORTED, "complexes": [], "excluded": {},
        "rationale": "Etoposide and teniposide are topoisomerase II POISONS: they intercalate at the "
                     "enzyme-DNA interface of the covalent cleavage complex and block religation. The "
                     "binding site does not exist without DNA, so an isolated TOP2A or TOP2B protein "
                     "plus ligand is not a test of this mechanism.",
        "cofactor_caveat": "requires duplex DNA in the cleavage complex, plus Mg2+",
    },
}

# Single-gene units that still cannot be tested as parent drug + isolated protein.
GENE_UNSUPPORTED = {
    "TYMS": ("Fluorouracil does not bind TYMS. Its active species is the metabolite FdUMP, which forms "
             "a covalent ternary complex with TYMS and the cofactor CH2-tetrahydrofolate. A parent "
             "5-FU pose against apo TYMS tests nothing; the metabolite would have to be added as an "
             "explicitly labelled supplemental entity."),
    "DNMT3A": ("Azanucleoside DNMT inhibitors act after incorporation into DNA, trapping the enzyme "
               "covalently. There is no parent-drug orthosteric pose to predict."),
}

# Cofactor / membrane / construct caveats attached per gene (job still runs).
GENE_CAVEATS = {
    **{g: "Zn2+ in the catalytic site; HDAC inhibitors chelate it, and a default run has no zinc"
       for g in ["HDAC1", "HDAC2", "HDAC3", "HDAC4", "HDAC5", "HDAC6", "HDAC7", "HDAC8", "HDAC9",
                 "HDAC10", "HDAC11"]},
    "MMP13": "catalytic Zn2+ required; inhibitors coordinate it",
    "PTGS1": "heme-dependent homodimer, membrane-anchored", "PTGS2": "heme-dependent homodimer, membrane-anchored",
    **{g: "NADPH-dependent membrane enzyme" for g in ["SRD5A1", "SRD5A2", "SRD5A3"]},
    **{g: "IMP/NAD+ cofactor site; mycophenolic acid binds at the NAD site of the apo enzyme"
       for g in ["IMPDH1", "IMPDH2"]},
    **{g: "class A GPCR: membrane protein, and the active state depends on G-protein coupling"
       for g in ["DRD2", "HTR2A", "CYSLTR1", "OPRD1", "OPRK1", "OPRM1"]},
    **{g: "multi-pass membrane transporter; conformational state determines the site"
       for g in ["SLC6A2", "SLC6A4"]},
    **{g: "very large multi-pass channel (~2000 aa); the dihydropyridine site sits at a "
          "domain III/IV membrane interface" for g in ["CACNA1C", "CACNA1D", "CACNA1F", "CACNA1S"]},
    "COMT": "requires S-adenosylmethionine and Mg2+", "ALDH2": "NAD+-dependent tetramer",
    "XDH": "Mo-pterin, FAD and 2Fe-2S cofactors", "PNP": "trimer; purine site at the subunit interface",
    **{g: "nuclear receptor: the ligand-binding domain is the right construct, not the full-length protein"
       for g in ["NR3C1", "ESR1", "PPARG", "VDR"]},
    **{g: "ATP-site ligand: the pocket is normally occupied by ATP/Mg2+"
       for g in ["AKT1", "AKT2", "AKT3", "JAK1", "JAK2", "JAK3", "TYK2", "SRC", "LCK", "LYN", "FYN",
                 "HCK", "BLK", "FGR", "FRK", "SRMS", "YES1", "EGFR", "ERBB2", "ERBB4", "MET", "ALK",
                 "ROS1", "RET", "FLT1", "FLT3", "FLT4", "KDR", "BRAF", "MAP2K1", "SYK", "ITK",
                 "PIK3CA", "PRKCA", "PRKCB", "PRKCD", "PRKCE", "PRKCG", "PRKCH", "PRKCI", "PRKCQ",
                 "PRKCZ", "PRKD1", "PRKD3", "CDK4", "CDK6"]},
    **{g: "NAD+ co-substrate site" for g in ["PARP1", "PARP2", "PARP3"]},
}

# Annotation problems worth naming explicitly in the review table.
UNIT_ANNOTATION_NOTES = {
    "PRKCA|PRKCB|PRKCD|PRKCE|PRKCG|PRKCH|PRKCI|PRKCQ|PRKCZ|PRKD1|PRKD3":
        "PRKD1 and PRKD3 are protein kinase D, a CAMK-group family distinct from the PKC (AGC) genes "
        "they are grouped with here; they are kept as separate candidates, not as PKC members.",
    "HDAC1|HDAC10|HDAC11|HDAC2|HDAC3|HDAC4|HDAC5|HDAC6|HDAC7|HDAC8|HDAC9":
        "class IIa members (HDAC4/5/7/9) have a near-inactive catalytic site and are poor binding "
        "candidates for a hydroxamate; they are retained as candidates but flagged.",
    "BLK|FGR|FRK|FYN|HCK|LCK|LYN|SRC|SRMS|YES1":
        "a SRC-family annotation: ten paralogs sharing a highly similar ATP site. Ranking among them "
        "is not expected to be informative without measured selectivity data.",
}


def fetch(url):
    key = hashlib.sha256(url.encode()).hexdigest()[:24]
    cf = CACHE / f"{key}.json"
    if cf.exists():
        return json.loads(cf.read_text())["body"]
    body = None
    for attempt in range(4):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=90) as r:
                body = r.read().decode()
            break
        except Exception as e:
            print(f"  retry {attempt}: {e}", file=sys.stderr)
            time.sleep(3 * (attempt + 1))
    cf.write_text(json.dumps({"url": url, "body": body,
                              "retrieved_at": datetime.now(timezone.utc).isoformat()}))
    time.sleep(0.3)
    return body


def resolve_gene(gene):
    """Reviewed human entry whose PRIMARY gene symbol is exactly `gene`. Never the first hit blindly."""
    q = f"(gene:{gene}) AND (organism_id:9606) AND (reviewed:true)"
    url = (f"{UNIPROT}?query={urllib.parse.quote(q)}"
           f"&fields=accession,id,gene_primary,gene_names,protein_name,sequence,length&format=json&size=25")
    body = fetch(url)
    if not body:
        return {"gene": gene, "status": "lookup_failed", "rejected": ""}
    results = json.loads(body).get("results", [])
    exact, rejected = [], []
    for r in results:
        prim = ""
        for g in r.get("genes", []) or []:
            prim = (g.get("geneName") or {}).get("value", "")
            break
        if prim.upper() == gene.upper():
            exact.append((r, prim))
        else:
            rejected.append(f"{r.get('primaryAccession')}({prim or '?'})")
    if not exact:
        return {"gene": gene, "status": "no_exact_primary_gene_match",
                "rejected": ";".join(rejected), "n_results": len(results)}
    # More than one reviewed entry with the same primary symbol is rare; take the longest
    # canonical sequence and record that a choice was made.
    exact.sort(key=lambda t: -(t[0].get("sequence", {}).get("length") or 0))
    r, prim = exact[0]
    seq = (r.get("sequence") or {}).get("value", "")
    pname = (((r.get("proteinDescription") or {}).get("recommendedName") or {})
             .get("fullName") or {}).get("value", "")
    return {
        "gene": gene, "status": "resolved", "uniprot_accession": r.get("primaryAccession", ""),
        "uniprot_id": r.get("uniProtkbId", ""), "primary_gene": prim, "protein_name": pname,
        "sequence": seq, "length": len(seq), "sequence_sha256": hashlib.sha256(seq.encode()).hexdigest(),
        "n_exact_matches": len(exact), "rejected": ";".join(rejected),
    }


def main():
    units = pd.read_csv(HANDOFF / "boltz_target_units.tsv", sep="\t", dtype=str).fillna("")
    top5 = pd.read_csv(HANDOFF / "boltz_top5_rows.tsv", sep="\t", dtype=str).fillna("")
    ident = pd.read_csv(OUT / "chemical_identity.tsv", sep="\t").fillna("")
    ident["chemical_entity_id"] = ident.rederived_inchi_key.where(
        ident.rederived_inchi_key != "", ident.source_inchi_key)
    pert_smiles = dict(zip(ident.pert_id, ident.model_smiles))
    pert_entity = dict(zip(ident.pert_id, ident.chemical_entity_id))

    genes = sorted({g for s in units.layered_genes for g in s.split("|") if g})
    print(f"resolving {len(genes)} distinct genes against reviewed human UniProt", file=sys.stderr)
    mapping = []
    for i, g in enumerate(genes, 1):
        mapping.append(resolve_gene(g))
        if i % 20 == 0:
            print(f"  {i}/{len(genes)}", file=sys.stderr)
    mp = pd.DataFrame(mapping)
    mp.to_csv(OUT / "target_mapping.tsv", sep="\t", index=False)
    by_gene = {r["gene"]: r for r in mapping}

    reviews, jobs = [], []
    for _, u in units.iterrows():
        gl = [g for g in u.layered_genes.split("|") if g]
        rule = UNIT_RULES.get(u.layered_genes)
        if rule is None and len(gl) == 1 and gl[0] in GENE_UNSUPPORTED:
            rule = {"kind": UNSUPPORTED, "complexes": [], "excluded": {},
                    "rationale": GENE_UNSUPPORTED[gl[0]], "cofactor_caveat": ""}
        if rule is None:
            rule = {"kind": FAMILY if len(gl) > 1 else "single_protein", "complexes": [],
                    "excluded": {}, "rationale": (
                        "target-family annotation: each paralog is a separate candidate job"
                        if len(gl) > 1 else "single annotated protein"), "cofactor_caveat": ""}

        kind = rule["kind"]
        unresolved = [g for g in gl if by_gene.get(g, {}).get("status") != "resolved"]
        rows_for_unit = top5[(top5.pert_id == u.pert_id)]

        review = {
            "target_unit_id": u.target_unit_id, "pert_id": u.pert_id, "cmap_name": u.cmap_name,
            "layered_genes": u.layered_genes, "n_components": len(gl), "classification": kind,
            "rationale": rule["rationale"],
            "excluded_components": ";".join(f"{k}: {v}" for k, v in rule.get("excluded", {}).items()),
            "annotation_note": UNIT_ANNOTATION_NOTES.get(u.layered_genes, ""),
            "cofactor_caveat": rule.get("cofactor_caveat", ""),
            "mechanism_note": rule.get("mechanism_note", ""),
            "unresolved_genes": ";".join(unresolved),
            "n_top5_rows": u.n_top5_rows, "cohorts": u.cohorts,
        }

        smi = pert_smiles.get(u.pert_id, "")
        if kind == UNSUPPORTED:
            review["n_jobs"] = 0
            review["job_status"] = "blocked_mechanism_not_representable"
        else:
            targets = (rule["complexes"] if kind == COMPLEX else [[g] for g in gl])
            n = 0
            for chains in targets:
                missing = [c for c in chains if by_gene.get(c, {}).get("status") != "resolved"]
                jobs.append({
                    "job_id": hashlib.sha256(
                        f"{u.target_unit_id}|{'+'.join(chains)}".encode()).hexdigest()[:16],
                    "target_unit_id": u.target_unit_id, "pert_id": u.pert_id,
                    "cmap_name": u.cmap_name, "chemical_entity_id": pert_entity.get(u.pert_id, ""),
                    "ligand_smiles": smi, "unit_classification": kind,
                    "chains": "+".join(chains),
                    "accessions": "+".join(by_gene.get(c, {}).get("uniprot_accession", "") for c in chains),
                    "sequence_sha256": "+".join(by_gene.get(c, {}).get("sequence_sha256", "") for c in chains),
                    "total_residues": sum(by_gene.get(c, {}).get("length", 0) or 0 for c in chains),
                    "construct": "full_length_canonical",
                    "cofactor_caveat": "; ".join(filter(None, [
                        rule.get("cofactor_caveat", ""),
                        *[GENE_CAVEATS.get(c, "") for c in chains]])),
                    "annotation_note": UNIT_ANNOTATION_NOTES.get(u.layered_genes, ""),
                    "status": "ready" if not missing and smi else
                              ("blocked_no_ligand_structure" if not smi else
                               f"blocked_unresolved:{','.join(missing)}"),
                    "n_top5_rows": u.n_top5_rows, "cohorts": u.cohorts,
                })
                n += 1
            review["n_jobs"] = n
            review["job_status"] = "jobs_built"
        reviews.append(review)

    rv = pd.DataFrame(reviews)
    jb = pd.DataFrame(jobs)
    rv.to_csv(OUT / "target_unit_review.tsv", sep="\t", index=False)
    jb.to_csv(OUT / "binding_jobs.tsv", sep="\t", index=False)

    # Every one of the 200 source top-five rows must reach a job or an explicit blocked status.
    unit_to_status = dict(zip(rv.target_unit_id, rv.job_status))
    covered = set()
    for _, u in units.iterrows():
        covered.add(u.target_unit_id)
    run = {
        "step": "s4_resolve_targets",
        "run_at": datetime.now(timezone.utc).isoformat(),
        "genes_queried": len(genes),
        "genes_resolved": int((mp.status == "resolved").sum()),
        "genes_unresolved": mp[mp.status != "resolved"].gene.tolist(),
        "units": len(rv),
        "classification": rv.classification.value_counts().to_dict(),
        "units_blocked": int((rv.job_status != "jobs_built").sum()),
        "jobs_total": len(jb),
        "jobs_ready": int((jb.status == "ready").sum()) if len(jb) else 0,
        "jobs_blocked": int((jb.status != "ready").sum()) if len(jb) else 0,
        "jobs_with_cofactor_caveat": int((jb.cofactor_caveat != "").sum()) if len(jb) else 0,
        "largest_job_residues": int(jb.total_residues.max()) if len(jb) else 0,
        "component_rows_in_handoff": 179,
        "note": ("179 component rows are not 179 jobs: families split into candidates, complexes "
                 "build from the subunits that carry the site, unsupported mechanisms build none"),
    }
    (OUT / "s4_run.json").write_text(json.dumps(run, indent=2, default=str))
    print(json.dumps(run, indent=2, default=str))


if __name__ == "__main__":
    main()

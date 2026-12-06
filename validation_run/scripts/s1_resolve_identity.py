#!/usr/bin/env python
"""SPEC step 1: resolve the exact chemical identity of every ranked LINCS compound.

For each of the 278 records in admet_compounds.tsv:
  1. Look the compound up by its SOURCE FULL InChIKey - first ChEMBL, then PubChem.
     The source InChIKey, not the drug name and not the FDA ingredient, is the key:
     the handoff deliberately keeps the LINCS compound (e.g. betamethasone) rather
     than the FDA ingredient (BETAMETHASONE DIPROPIONATE), and a name lookup would
     silently swap one for the other.
  2. Re-derive the InChIKey from the structure the service returned, with RDKit, and
     compare it to the source key. Full 27-character match is the only "exact" result;
     a shared first block (same connectivity, different stereo/isotope) is recorded as
     a stereo/protonation difference, never as a match.
  3. Record the raw response, its URL, the retrieval timestamp and a SHA-256 of the
     response body, so every structure is traceable to what the service actually said.

Nothing is fabricated: a compound that cannot be resolved keeps an explicit status and
no SMILES, and stays visible in the coverage report.

Outputs (validation_run/outputs/):
  chemical_identity.tsv   one row per source record, with resolution + evidence columns
  s1_run.json             counts, status tally, provenance
Raw responses are cached under validation_run/cache/identity/ and reused on re-run.
"""
import hashlib
import json
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

RUN = Path(__file__).resolve().parents[1]
HANDOFF = RUN.parent / "docs/validation/lab_gpu_handoff"
SRC = HANDOFF / "admet_compounds.tsv"
CACHE = RUN / "cache/identity"
OUT = RUN / "outputs"
CACHE.mkdir(parents=True, exist_ok=True)
OUT.mkdir(parents=True, exist_ok=True)

CHEMBL = "https://www.ebi.ac.uk/chembl/api/data"
PUBCHEM = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
# Generic client name on purpose: no user or project identifying information leaves this machine.
UA = "repurposing-validation/1.0 (structure resolution; python-urllib)"


def fetch(url, pause=0.34):
    """GET with a small delay, retries on transient errors. Returns (body, status) or (None, status)."""
    key = hashlib.sha256(url.encode()).hexdigest()[:24]
    cf = CACHE / f"{key}.json"
    if cf.exists():
        d = json.loads(cf.read_text())
        return d["body"], d["status"]
    body, status = None, None
    for attempt in range(4):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=60) as r:
                body, status = r.read().decode(), r.status
            break
        except urllib.error.HTTPError as e:
            status = e.code
            if e.code == 404:  # a real "not found", not a transient failure
                body = None
                break
            time.sleep(2 * (attempt + 1))
        except Exception as e:
            status = f"error:{type(e).__name__}"
            time.sleep(2 * (attempt + 1))
    cf.write_text(json.dumps({"url": url, "body": body, "status": status,
                              "retrieved_at": datetime.now(timezone.utc).isoformat()}))
    time.sleep(pause)
    return body, status


def chembl_by_inchikey(ik):
    url = f"{CHEMBL}/molecule.json?molecule_structures__standard_inchi_key={urllib.parse.quote(ik)}"
    body, _ = fetch(url)
    if not body:
        return None, url, None
    d = json.loads(body)
    mols = d.get("molecules") or []
    if not mols:
        return None, url, hashlib.sha256(body.encode()).hexdigest()
    return mols[0], url, hashlib.sha256(body.encode()).hexdigest()


def pubchem_by_inchikey(ik):
    # PubChem renamed these properties: IsomericSMILES -> SMILES (stereochemistry kept) and
    # CanonicalSMILES -> ConnectivitySMILES (stereochemistry STRIPPED). The service silently
    # ignores the old names and answers with the new ones, so ask for the new names and keep
    # the old ones only as a fallback for older cached responses.
    url = (f"{PUBCHEM}/compound/inchikey/{urllib.parse.quote(ik)}/property/"
           f"SMILES,ConnectivitySMILES,InChIKey,MolecularFormula/JSON")
    body, _ = fetch(url)
    if not body:
        return None, url, None
    try:
        props = json.loads(body)["PropertyTable"]["Properties"][0]
    except Exception:
        return None, url, hashlib.sha256(body.encode()).hexdigest()
    return props, url, hashlib.sha256(body.encode()).hexdigest()


def pubchem_smiles(props):
    """Pick the stereochemistry-bearing field; never fall back to a connectivity-only SMILES silently."""
    for k in ("SMILES", "IsomericSMILES"):
        if props.get(k):
            return props[k], k
    for k in ("ConnectivitySMILES", "CanonicalSMILES"):
        if props.get(k):
            return props[k], k  # stereochemistry absent; the InChIKey comparison will show it
    return None, None


def inchikey_from_smiles(smi):
    if not smi:
        return None, None
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return None, "rdkit_parse_failed"
    try:
        return Chem.MolToInchiKey(m), None
    except Exception as e:
        return None, f"rdkit_inchi_failed:{type(e).__name__}"


def compare(src_ik, got_ik):
    """Classify the agreement between the source key and the key re-derived from the structure."""
    if not got_ik:
        return "unresolved"
    if got_ik == src_ik:
        return "exact_match"
    if got_ik.split("-")[0] == src_ik.split("-")[0]:
        # same connectivity: stereochemistry, isotopes or protonation differ
        if got_ik.split("-")[1] == src_ik.split("-")[1]:
            return "protonation_or_isotope_differs"
        return "stereochemistry_differs"
    return "structure_mismatch"


def main():
    src = pd.read_csv(SRC, sep="\t", dtype=str).fillna("")
    print(f"{len(src)} source records, {src.source_inchi_key.nunique()} distinct source InChIKeys",
          file=sys.stderr)

    rows = []
    for i, r in src.iterrows():
        ik, cid = r.source_inchi_key.strip(), r.source_chembl_id.strip()
        rec = {
            "pert_id": r.pert_id, "cmap_name": r.cmap_name,
            "source_inchi_key": ik, "source_chembl_id": cid,
            "fda_ingredients": r.fda_ingredients, "n_ranked_rows": r.n_ranked_rows,
            "cohorts": r.cohorts, "in_boltz_top5": r.in_boltz_top5,
            "resolved_source": "", "resolved_chembl_id": "", "resolved_pref_name": "",
            "original_smiles": "", "model_smiles": "", "transformation_log": "",
            "rederived_inchi_key": "", "identity_status": "", "identity_detail": "",
            "parent_or_metabolite": "parent", "evidence_url": "", "evidence_sha256": "",
            "retrieved_at": datetime.now(timezone.utc).date().isoformat(),
            "exception_reason": "",
        }

        mol, url, h = chembl_by_inchikey(ik)
        smi = None
        if mol:
            st = mol.get("molecule_structures") or {}
            smi = st.get("canonical_smiles")  # ChEMBL's "canonical" field carries stereochemistry
            rec.update(resolved_source="chembl_inchikey", resolved_chembl_id=mol.get("molecule_chembl_id", ""),
                       resolved_pref_name=mol.get("pref_name") or "", evidence_url=url, evidence_sha256=h or "")
        if not smi:
            props, url2, h2 = pubchem_by_inchikey(ik)
            if props:
                smi, field = pubchem_smiles(props)
                rec.update(resolved_source="pubchem_inchikey", evidence_url=url2, evidence_sha256=h2 or "")
                if field in ("ConnectivitySMILES", "CanonicalSMILES"):
                    rec["identity_detail"] = f"pubchem field {field}: connectivity only, stereochemistry absent"
                elif field:
                    rec["identity_detail"] = f"pubchem field {field}"
            elif not mol:
                rec.update(resolved_source="", evidence_url=url2 or url, evidence_sha256=h2 or "")

        # If ChEMBL's structure does not re-derive the source key (e.g. ipratropium, whose
        # tropate stereocentre is unspecified in ChEMBL), ask PubChem for the same InChIKey and
        # prefer its structure ONLY when that one is an exact match. Otherwise keep ChEMBL's and
        # let the status record the difference - never silently accept a different stereoisomer.
        if smi:
            got_c, _ = inchikey_from_smiles(smi)
            if got_c != ik:
                props, url2, h2 = pubchem_by_inchikey(ik)
                if props:
                    alt, field = pubchem_smiles(props)
                    got_p, _ = inchikey_from_smiles(alt) if alt else (None, None)
                    if got_p == ik:
                        smi = alt
                        rec.update(resolved_source="pubchem_inchikey_after_chembl_stereo_mismatch",
                                   evidence_url=url2, evidence_sha256=h2 or "")
                        rec["identity_detail"] = (
                            f"chembl structure re-derived {got_c} (stereochemistry unspecified or "
                            f"different); pubchem field {field} matches the source key exactly")
                    else:
                        rec["identity_detail"] = (
                            f"chembl re-derived {got_c}; pubchem re-derived {got_p}; "
                            f"neither matches the source key")
                else:
                    rec["identity_detail"] = (
                        f"chembl structure re-derived {got_c}, not the source key: ChEMBL's stored "
                        f"InChIKey and its SMILES disagree (at least one stereocentre is left "
                        f"undefined in the SMILES). PubChem has no record for the exact source key.")

        if smi:
            rec["original_smiles"] = smi
            rec["model_smiles"] = smi  # no standardization applied at this stage; see transformation_log
            rec["transformation_log"] = "none"
            got, err = inchikey_from_smiles(smi)
            rec["rederived_inchi_key"] = got or ""
            rec["identity_status"] = compare(ik, got)
            if err:
                rec["identity_detail"] = "; ".join(x for x in (rec["identity_detail"], err) if x)
        else:
            rec["identity_status"] = "unresolved"
            rec["identity_detail"] = "no structure returned by ChEMBL or PubChem for the source InChIKey"

        # Flag the FDA-ingredient divergence the spec warns about (reporting only, never a substitution).
        if r.fda_ingredients and r.cmap_name:
            if r.cmap_name.strip().upper() not in [x.strip().upper() for x in r.fda_ingredients.split("|")]:
                rec["exception_reason"] = (f"LINCS compound '{r.cmap_name}' differs from FDA ingredient "
                                           f"'{r.fda_ingredients}'; LINCS compound retained")
        rows.append(rec)
        if (i + 1) % 25 == 0:
            print(f"  {i + 1}/{len(src)}", file=sys.stderr)

    df = pd.DataFrame(rows)
    df.to_csv(OUT / "chemical_identity.tsv", sep="\t", index=False)

    tally = df.identity_status.value_counts().to_dict()
    # Distinct model inputs = distinct re-derived keys among exactly-resolved records.
    ok = df[df.identity_status == "exact_match"]
    run = {
        "step": "s1_resolve_identity",
        "run_at": datetime.now(timezone.utc).isoformat(),
        "source_file": str(SRC.relative_to(RUN.parent)),
        "source_records": len(df),
        "source_distinct_inchikeys": int(src.source_inchi_key.nunique()),
        "identity_status": tally,
        "resolved_source": df.resolved_source.replace("", "none").value_counts().to_dict(),
        "exact_records": int(len(ok)),
        "distinct_model_inputs_exact": int(ok.rederived_inchi_key.nunique()),
        "fda_ingredient_divergences": int((df.exception_reason != "").sum()),
        "rdkit_version": Chem.rdBase.rdkitVersion,
    }
    (OUT / "s1_run.json").write_text(json.dumps(run, indent=2))
    print(json.dumps(run, indent=2))


if __name__ == "__main__":
    main()

#!/usr/bin/env python
"""TIER 2 (f): a prioritised worklist for expanding the affinity and pose reference sets.

The two weakest results in this run are weak for the same reason - too few references:

  - BAPULM's null result (s22, s29) rests on ~11 powered within-target groups. A null result on
    11 groups is suggestive, not conclusive.
  - Boltz-2's pose success (s16, s30) rests on 3 structures. Three successes cannot support a
    success RATE, which is why none is reported.

Both scale the same way: add ranked targets that have BOTH a curated ChEMBL assay series (enough
distinct ligands with pChEMBL values on one target and one measurement type to rank WITHIN the
target) and a holo PDB structure (ligand-bound, so a predicted pose has something to be compared
against). The curation machinery already exists - s4 resolved 106 genes to reviewed human UniProt
entries and built 153 binding jobs over 94 target units - so this step does not re-curate anything.
It asks, for every target already resolved, how much reference data is available, and ranks the
targets by how much each would add.

This script does NOT download assay series or structures. It produces the worklist and the counts
behind it, so the expansion can be scoped before it is run. That boundary is deliberate: pulling
~100 assay series and ~100 structures is a different size of job and should be a decision, not a
side effect of a survey.

Two counts per target:

  ChEMBL  single-protein human target matched on UniProt accession; activities with a pChEMBL
          value, broken out by standard type (Ki / IC50 / Kd). Types are counted SEPARATELY and
          never pooled: s22 found that pooling assay types across a target is exactly what
          manufactures a spurious within-target correlation, because the types have different
          dynamic ranges. The usable series is the LARGEST single type, not the sum.

  PDB     entries carrying that accession AND at least one non-polymer entity. A non-polymer
          entity is not necessarily the ligand of interest - it may be a buffer component, an
          ion or a cryoprotectant - so this is an upper bound on usable holo structures and is
          labelled as such. The best-resolution entries are listed so the shortlist can be
          checked by hand.

Priority is deliberately conservative: a target counts as affinity-ready only at >= MIN_LIGANDS
distinct ligands in one assay type, because fewer cannot support a rank correlation, and
pose-ready only if a holo entry exists at all.

Outputs: reference_set_worklist.tsv, s36_reference_worklist.json
"""
import csv
import json
import statistics as st
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

RUN = Path(__file__).resolve().parents[1]
OUT = RUN / "outputs"

# A generic client name: no user, project or contact details are sent to either service.
UA = {"User-Agent": "admet-validation-worklist/1.0 (automated research query)"}
CHEMBL = "https://www.ebi.ac.uk/chembl/api/data"
RCSB = "https://search.rcsb.org/rcsbsearch/v2/query"
TYPES = ("Ki", "IC50", "Kd")
MIN_LIGANDS = 8          # below this a within-target Spearman is not interpretable (s29)
PAUSE = 0.55             # be polite to both public services
RETRIES = 4
LIGAND_PAGE = 200        # one page per assay type; see series_size()
CACHE = "s36_target_cache.jsonl"   # per-target, per-service; makes the survey resumable
CIRCUIT_TRIP = 4         # consecutive hard failures before a service is declared down


def _req(req):
    last = None
    for i in range(RETRIES):
        try:
            with urllib.request.urlopen(req, timeout=60) as r:
                # RCSB answers a query with no hits as 204 No Content and an empty body, which
                # is a real answer ("zero structures"), not a transport failure. json.load would
                # raise on it.
                body = r.read()
                if not body.strip():
                    return None
                return json.loads(body)
        except json.JSONDecodeError:
            return None
        except (urllib.error.URLError, urllib.error.HTTPError, TimeoutError, OSError) as ex:
            last = ex
            code = getattr(ex, "code", None)
            if code in (400, 404):           # a real answer, not a transport failure
                return None
            time.sleep(3.0 * (i + 1))
    raise RuntimeError(f"giving up after {RETRIES} tries: {last}")


def get(url):
    return _req(urllib.request.Request(url, headers=UA))


def post(url, body):
    return _req(urllib.request.Request(
        url, data=json.dumps(body).encode(),
        headers={**UA, "Content-Type": "application/json"}))


class Circuit:
    """Stop hammering a service that is down.

    ChEMBL's REST API went down mid-survey once already. Without this, every remaining target
    costs RETRIES rounds of backoff - about 30 s each - to learn the same thing the previous
    target just learned. After CIRCUIT_TRIP consecutive hard failures the service is marked
    down and the rest of its queries are skipped and recorded as NOT ATTEMPTED, which is a
    different thing from "queried and found nothing" and is stored as such. The cache then lets
    a later run pick up exactly those targets.
    """

    def __init__(self, name):
        self.name, self.streak, self.down = name, 0, False

    def ok(self):
        self.streak = 0

    def fail(self):
        self.streak += 1
        if self.streak >= CIRCUIT_TRIP and not self.down:
            self.down = True
            print(f"  !! {self.name} has failed {self.streak} times in a row - treating it as "
                  f"down and skipping it for the rest of this run. Re-run to resume.", flush=True)
        return self.down


def load_cache(path):
    """Per-target, per-service results from previous runs."""
    cache = {}
    if path.exists():
        for line in path.read_text().splitlines():
            line = line.strip()
            if not line:
                continue
            try:
                rec = json.loads(line)
            except json.JSONDecodeError:
                continue          # a run killed mid-write leaves at most one partial line
            acc = rec.get("uniprot_accession")
            if not acc:
                continue
            cur = cache.setdefault(acc, {})
            # later lines win, but never let a failure overwrite a success
            for part in ("chembl", "pdb"):
                if rec.get(part) and (rec[part].get("ok") or part not in cur):
                    cur[part] = rec[part]
    return cache


def append_cache(path, rec):
    with path.open("a") as f:
        f.write(json.dumps(rec) + "\n")


def chembl_target(acc):
    """UniProt accession -> single-protein human ChEMBL target, or None."""
    d = get(f"{CHEMBL}/target.json?target_components__accession={urllib.parse.quote(acc)}"
            f"&target_type=SINGLE%20PROTEIN&limit=10")
    time.sleep(PAUSE)
    if not d:
        return None, None
    for t in d.get("targets", []):
        if t.get("organism") == "Homo sapiens":
            return t["target_chembl_id"], t.get("pref_name")
    ts = d.get("targets") or []
    return (ts[0]["target_chembl_id"], ts[0].get("pref_name")) if ts else (None, None)


def series_size(tid, stype):
    """How many pChEMBL-valued measurements, and how many DISTINCT ligands, of one assay type.

    The distinct-ligand count is what bounds a within-target rank test; the measurement count
    does not, because one ligand measured twenty times still gives one rank.

    One request per assay type: a single page carries both `total_count` and the records needed
    to count distinct ligands. When the series is larger than the page, the distinct count is a
    LOWER BOUND and is flagged as such - which costs nothing here, because any target with more
    than a page of measurements is already far above the MIN_LIGANDS floor and its exact count
    cannot change its priority. Paginating those targets fully was what made this survey heavy
    enough for ChEMBL to start refusing it.
    """
    d = get(f"{CHEMBL}/activity.json?target_chembl_id={tid}&standard_type={stype}"
            f"&pchembl_value__isnull=false&limit={LIGAND_PAGE}&only=molecule_chembl_id")
    time.sleep(PAUSE)
    if not d:
        return 0, 0, False
    n = d["page_meta"]["total_count"]
    if n == 0:
        return 0, 0, False
    seen = {a["molecule_chembl_id"] for a in d.get("activities", [])
            if a.get("molecule_chembl_id")}
    return n, len(seen), n > LIGAND_PAGE


def holo_entries(acc):
    """PDB entries for this accession that carry at least one non-polymer entity."""
    q = {"query": {"type": "group", "logical_operator": "and", "nodes": [
            {"type": "terminal", "service": "text", "parameters": {
                "attribute": "rcsb_polymer_entity_container_identifiers."
                             "reference_sequence_identifiers.database_accession",
                "operator": "exact_match", "value": acc}},
            {"type": "terminal", "service": "text", "parameters": {
                "attribute": "rcsb_polymer_entity_container_identifiers."
                             "reference_sequence_identifiers.database_name",
                "operator": "exact_match", "value": "UniProt"}},
            {"type": "terminal", "service": "text", "parameters": {
                "attribute": "rcsb_entry_info.nonpolymer_entity_count",
                "operator": "greater", "value": 0}}]},
         "return_type": "entry",
         "request_options": {"paginate": {"start": 0, "rows": 5},
                             "sort": [{"sort_by": "rcsb_entry_info.resolution_combined",
                                       "direction": "asc"}]}}
    d = post(RCSB, q)
    time.sleep(PAUSE)
    if not d:
        return 0, []
    return d.get("total_count", 0), [h["identifier"] for h in d.get("result_set", [])[:5]]


def main():
    tm = [r for r in csv.DictReader((OUT / "target_mapping.tsv").open(), delimiter="\t")
          if r.get("uniprot_accession")]
    if not tm:
        sys.exit("target_mapping.tsv has no resolved accessions; run s4 first")

    # which targets the current reference sets already cover, so "adds" means adds
    covered_aff = set()
    f = OUT / "bapulm_within_target_ranking.tsv"
    if f.exists():
        for r in csv.DictReader(f.open(), delimiter="\t"):
            pid = r.get("pair_id", "")
            if "_" in pid:
                covered_aff.add(pid.rsplit("_", 1)[1])
    covered_pose = set()
    f = OUT / "boltz_pose_validation.tsv"
    if f.exists():
        for r in csv.DictReader(f.open(), delimiter="\t"):
            for k in ("gene", "target", "target_unit_id", "job_id"):
                if r.get(k):
                    covered_pose.add(r[k].split("_")[-1])
                    break

    # how many ranked rows each gene's drugs account for, so priority follows production impact
    weight = {}
    f = OUT / "binding_jobs.tsv"
    if f.exists():
        for r in csv.DictReader(f.open(), delimiter="\t"):
            for g in (r.get("chains") or "").replace(";", ",").split(","):
                g = g.strip()
                if g:
                    weight[g] = weight.get(g, 0) + 1

    cache_path = OUT / CACHE
    cache = load_cache(cache_path)
    n_cached = sum(1 for a in cache.values() if a.get("chembl", {}).get("ok")
                   and a.get("pdb", {}).get("ok"))
    if cache:
        print(f"resuming: {n_cached} of {len(tm)} targets already complete in {cache_path.name}",
              flush=True)
    cb_chembl, cb_pdb = Circuit("ChEMBL"), Circuit("RCSB")

    rows = []
    for i, r in enumerate(tm, 1):
        gene, acc = r["gene"], r["uniprot_accession"]
        have = cache.get(acc, {})
        ch, pdb = have.get("chembl"), have.get("pdb")
        done = bool(ch and ch.get("ok") and pdb and pdb.get("ok"))
        print(f"[{i}/{len(tm)}] {gene} ({acc})" + ("  [cached]" if done else ""), flush=True)

        # ---- ChEMBL half -------------------------------------------------------------
        if ch and ch.get("ok"):
            tid, pref = ch.get("tid"), ch.get("pref")
            counts = {k: tuple(v) for k, v in ch.get("counts", {}).items()}
            truncated, ch_status = ch.get("truncated", False), "ok"
        elif cb_chembl.down:
            tid = pref = None
            counts, truncated = {}, False
            ch_status = "chembl_not_attempted: service down this run, re-run to resume"
        else:
            tid = pref = None
            counts, truncated, ch_status = {}, False, "ok"
            try:
                tid, pref = chembl_target(acc)
                if tid:
                    for stype in TYPES:
                        n, nl, trunc = series_size(tid, stype)
                        counts[stype] = (n, nl)
                        truncated = truncated or trunc
                cb_chembl.ok()
            except RuntimeError as ex:
                # A public service refusing one target is not a reason to lose the other 105.
                # The row is kept with its reason so the gap is visible, not silently absent.
                ch_status = f"chembl_failed: {ex}"
                print(f"    ChEMBL failed for {gene}: {ex}", flush=True)
                cb_chembl.fail()
            if ch_status == "ok":
                append_cache(cache_path, dict(
                    uniprot_accession=acc, gene=gene,
                    chembl=dict(ok=True, tid=tid, pref=pref,
                                counts={k: list(v) for k, v in counts.items()},
                                truncated=truncated)))

        best_type, best_n, best_lig = "", 0, 0
        for stype in TYPES:
            n, nl = counts.get(stype, (0, 0))
            if nl > best_lig:
                best_type, best_n, best_lig = stype, n, nl

        # ---- PDB half ----------------------------------------------------------------
        if pdb and pdb.get("ok"):
            n_holo, pdbs, pdb_status = pdb.get("n_holo", 0), pdb.get("pdbs", []), "ok"
        elif cb_pdb.down:
            n_holo, pdbs = -1, []
            pdb_status = "pdb_not_attempted: service down this run, re-run to resume"
        else:
            pdb_status = "ok"
            try:
                n_holo, pdbs = holo_entries(acc)
                cb_pdb.ok()
                append_cache(cache_path, dict(
                    uniprot_accession=acc, gene=gene,
                    pdb=dict(ok=True, n_holo=n_holo, pdbs=pdbs)))
            except RuntimeError as ex:
                n_holo, pdbs = -1, []
                pdb_status = f"pdb_failed: {ex}"
                print(f"    RCSB failed for {gene}: {ex}", flush=True)
                cb_pdb.fail()

        status = "; ".join(s for s in (ch_status, pdb_status) if s != "ok") or "ok"

        # A target whose data was never retrieved is UNKNOWN, not negative. Keeping these out
        # of the ready counts is the difference between "no assay series" and "not asked".
        aff_known = not ch_status.startswith(("chembl_failed", "chembl_not_attempted"))
        pose_known = not pdb_status.startswith(("pdb_failed", "pdb_not_attempted"))
        aff_ready = aff_known and best_lig >= MIN_LIGANDS
        pose_ready = pose_known and n_holo > 0
        if aff_ready and pose_ready:
            prio = "both"
        elif aff_ready:
            prio = "affinity only"
        elif pose_ready:
            prio = "pose only"
        elif not (aff_known and pose_known):
            prio = "unknown - not fully queried"
        else:
            prio = "neither"
        rows.append(dict(
            gene=gene, uniprot_accession=acc, chembl_target_id=tid or "NA",
            chembl_pref_name=pref or "NA",
            n_Ki=counts.get("Ki", (0, 0))[0], n_ligands_Ki=counts.get("Ki", (0, 0))[1],
            n_IC50=counts.get("IC50", (0, 0))[0], n_ligands_IC50=counts.get("IC50", (0, 0))[1],
            n_Kd=counts.get("Kd", (0, 0))[0], n_ligands_Kd=counts.get("Kd", (0, 0))[1],
            largest_single_type=best_type or "NA",
            n_measurements_largest=best_n, n_distinct_ligands_largest=best_lig,
            n_holo_pdb_entries=n_holo, best_resolution_pdb_ids=";".join(pdbs) or "NA",
            ligand_count_is_lower_bound="yes" if truncated else "no",
            query_status=status,
            n_binding_jobs=weight.get(gene, 0),
            already_in_affinity_set="yes" if gene in covered_aff else "no",
            already_in_pose_set="yes" if gene in covered_pose else "no",
            affinity_ready="yes" if aff_ready else ("unknown" if not aff_known else "no"),
            pose_ready="yes" if pose_ready else ("unknown" if not pose_known else "no"),
            priority=prio))

    # rank: new targets first, then those usable for both, then by series size
    def key(r):
        new = (r["already_in_affinity_set"] == "no") and (r["already_in_pose_set"] == "no")
        order = {"both": 0, "affinity only": 1, "pose only": 2,
                 "unknown - not fully queried": 3, "neither": 4}[r["priority"]]
        return (order, not new, -r["n_distinct_ligands_largest"], -r["n_holo_pdb_entries"])

    rows.sort(key=key)
    cols = list(rows[0])
    p = OUT / "reference_set_worklist.tsv"
    with p.open("w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    print(f"wrote {p} ({len(rows)} rows)")

    both = [r for r in rows if r["priority"] == "both"]
    new_both = [r for r in both if r["already_in_affinity_set"] == "no"]
    ligs = [r["n_distinct_ligands_largest"] for r in both]
    summary = dict(
        generated=datetime.now(timezone.utc).isoformat(timespec="seconds"),
        sources=["EBI ChEMBL REST API", "RCSB PDB Search API v2"],
        min_distinct_ligands_for_affinity=MIN_LIGANDS,
        n_targets_surveyed=len(rows),
        n_targets_with_a_failed_query=sum(1 for r in rows if r["query_status"] != "ok"),
        n_with_chembl_target=sum(1 for r in rows if r["chembl_target_id"] != "NA"),
        n_affinity_ready=sum(1 for r in rows if r["affinity_ready"] == "yes"),
        n_pose_ready=sum(1 for r in rows if r["pose_ready"] == "yes"),
        n_affinity_unknown=sum(1 for r in rows if r["affinity_ready"] == "unknown"),
        n_pose_unknown=sum(1 for r in rows if r["pose_ready"] == "unknown"),
        survey_complete=all(r["query_status"] == "ok" for r in rows),
        n_ready_for_both=len(both),
        n_ready_for_both_and_not_already_used=len(new_both),
        median_distinct_ligands_among_both=round(st.median(ligs), 1) if ligs else None,
        total_holo_entries_available=sum(r["n_holo_pdb_entries"] for r in both),
        current_affinity_groups=len(covered_aff),
        current_pose_structures=len(covered_pose),
        top_20_targets=[(r["gene"], r["largest_single_type"],
                         r["n_distinct_ligands_largest"], r["n_holo_pdb_entries"])
                        for r in rows[:20]],
        reading=("A target is affinity-ready only if ONE assay type has >= "
                 f"{MIN_LIGANDS} distinct ligands with pChEMBL values; types are never pooled, "
                 "because pooling across assay types is what manufactures a spurious "
                 "within-target correlation (s22). It is pose-ready if any PDB entry with that "
                 "accession carries a non-polymer entity."),
        limitation=("The holo count is an UPPER BOUND: a non-polymer entity may be a buffer "
                    "component, ion or cryoprotectant rather than a ligand at the site of "
                    "interest, so each shortlisted structure still needs the same by-hand check "
                    "the three pilot structures got. The ligand counts are an upper bound too - "
                    "they do not apply the assay-confidence and duplicate filters that s14 "
                    "applies when a series is actually curated, so a target near the floor may "
                    "fall below it on curation."),
        resume=(f"Per-target, per-service results are cached in outputs/{CACHE}. Re-running the "
                f"script skips what succeeded and retries only what failed or was skipped, so a "
                f"service outage costs a re-run rather than the whole survey. A target counted "
                f"as 'unknown' was never successfully queried - that is not the same as having "
                f"no data, and it is kept distinct from 'neither' throughout."),
        boundary=("This survey does not download assay series or structures. Expanding the "
                  "reference sets is a separate, larger job and should be chosen deliberately."),
    )
    (OUT / "s36_reference_worklist.json").write_text(json.dumps(summary, indent=1) + "\n")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Audit the saved LumA KEGG displays against the archived MCF7 response benchmark."""
import argparse
import base64
import csv
from collections import Counter, defaultdict
import gzip
import hashlib
import io
from itertools import combinations
import json
import math
from pathlib import Path
import re
from zipfile import ZipFile

UNIT = "BRCA-LumA"
PALBO = "BRD-K51313569"
PALBO_KEY = f"{UNIT}/{PALBO}/6"
SCREENS = ("NCI HTS384", "PRISM")


def embedded_json(html):
    return json.loads(re.search(r'<script id="payload" type="application/json">(.*?)</script>', html, re.S)[1])


def check_bh(rows, column):
    ordered = sorted(rows, key=lambda r: float(r["p"]), reverse=True)
    q = 1.0
    for i, r in enumerate(ordered):
        q = min(q, float(r["p"]) * len(rows) / (len(rows) - i))
        if not math.isclose(q, float(r[column]), abs_tol=1e-10):
            raise ValueError(f"{column} mismatch in {r['key']}, {r['path']}")


def pathway_evidence(html, atlas, pilot):
    encoded = re.search(r'download="Breast_KEGG_all_reversal_tests.tsv.gz" href="data:application/gzip;base64,([^"]+)', html)[1]
    raw = gzip.decompress(base64.b64decode(encoded))
    tests = list(csv.DictReader(io.StringIO(raw.decode()), delimiter="\t"))
    by_condition = defaultdict(list)
    for row in tests:
        by_condition[row["key"]].append(row)
    if set(by_condition) != set(atlas["conditions"]):
        raise ValueError("atlas condition keys differ between the payload and download")
    for key, rows in by_condition.items():
        if len(rows) != len({r["path"] for r in rows}) or len(rows) != atlas["conditions"][key]["tested"]:
            raise ValueError(f"duplicate or missing tests in {key}")
        check_bh(rows, "q")
    check_bh(tests, "global_q")
    cond = atlas["conditions"][PALBO_KEY]
    genes = atlas["genes"]
    drug = atlas["drugs"][PALBO]
    profile = atlas["profiles"][f"{PALBO}/6"]
    hits_by_path = {}
    pathways = []
    for r in by_condition[PALBO_KEY]:
        if float(r["q"]) > .05:
            continue
        hits = set(filter(None, r["genes"].split("|")))
        displayed = cond["tests"][r["path"]]
        if hits != set(displayed["hits"]) or len(hits) != int(r["k"]):
            raise ValueError(f"mismatched displayed hits for {r['path']}")
        for g in hits:
            z, e = genes[g]["z"][UNIT], profile["e"][g]
            if not (genes[g]["kind"] == "landmark" and z*e < 0 and abs(z) >= 1.96 and abs(e) >= 1):
                raise ValueError(f"reversal filter failed for {g}")
        hits_by_path[r["name"]] = hits
        pathways.append(dict(path=r["path"], name=r["name"], n=int(r["n"]), k=len(hits),
                             within_q=float(r["q"]), atlas_q=float(r["global_q"]),
                             hits=sorted(genes[g]["symbol"] for g in hits)))
    overlaps = []
    for (a, ga), (b, gb) in combinations(sorted(hits_by_path.items()), 2):
        overlaps.append(dict(pathways=[a,b], shared=sorted(genes[g]["symbol"] for g in ga & gb),
                             jaccard=len(ga & gb) / len(ga | gb)))
    counts = Counter(g for group in hits_by_path.values() for g in group)
    plotted = [pilot["genes"][g] for g in set(pilot["maps"]["hsa04110"]["genes"])]
    paired = [g for g in plotted if g["kind"] == "landmark" and g["z"] is not None and g["e"] is not None]
    opposite = [g for g in paired if g["z"]*g["e"] < 0]
    return dict(
        all_tests=len(tests), atlas_conditions=len(by_condition), palbo_tests=len(by_condition[PALBO_KEY]),
        within_hits_sorted=sorted(pathways, key=lambda p:(p["within_q"],p["name"])),
        atlas_wide_hits=sum(float(r["global_q"]) <= .05 for r in by_condition[PALBO_KEY]),
        all_luma_atlas_wide_hits=sum(r["subtype"] == UNIT and float(r["global_q"]) <= .05 for r in tests),
        paired_landmarks=cond["N"], screened_landmarks=cond["K"],
        memberships=sum(counts.values()), distinct_hits=len(counts),
        recurrent_hits=sorted(genes[g]["symbol"] for g,n in counts.items() if n > 1),
        overlaps=overlaps, rna_ids=profile["ids"], companion_wells=drug["nCompanion"],
        phospho_wells=drug["wells"], phospho_proteins=len(drug["sites"]),
        pilot_cell_cycle_plotted=dict(paired=len(paired), sign_only=len(opposite),
            screened=sum(abs(g["z"]) >= 1.96 and abs(g["e"]) >= 1 for g in opposite)),
        gene_trace={pilot["genes"][g]["symbol"]:dict(tumor_z=pilot["genes"][g]["z"],
            modz=profile["e"][g], p100_sites=drug["sites"].get(g, [])) for g in ("1019","5925")},
    )


def archive_table(archive, stem):
    with archive.open(f"outputs/{stem}.tsv") as f:
        return list(csv.DictReader(io.TextIOWrapper(f, encoding="utf-8"), delimiter="\t"))


def exact_index(rows, columns):
    index = {}
    for row in rows:
        key = tuple(float(row[c]) if c in ("pert_time","pert_dose") else row[c] for c in columns)
        if key in index:
            raise ValueError(f"duplicate join key {key}")
        index[key] = row
    return index


def response_evidence(archive, atlas):
    ranks = [r for r in archive_table(archive, "ranked_rows") if r["unit"] == UNIT]
    eligible = exact_index([r for r in archive_table(archive, "eligible_conditions") if r["unit"] == UNIT],
                           ("pert_id","pert_time","pert_dose","window"))
    measured = exact_index(archive_table(archive, "measured_at_dose"), ("chemical_entity_id","pert_dose","source"))
    conditions = []
    for key, c in atlas["conditions"].items():
        if c["unit"] != UNIT:
            continue
        drug = atlas["drugs"][c["drug"]]
        dose = float(drug["dose"])
        match = eligible.get((c["drug"], c["hour"], dose, c["window"]))
        entity = match["chemical_entity_id"] if match else None
        if match and float(match["gene_rank"]) != c["rank"]:
            raise ValueError(f"gene rank changed between sources for {key}")
        row = dict(key=key, name=drug["name"], entity=entity, dose_uM=dose, hours=c["hour"],
                   window=c["window"], gene_rank=c["rank"], assays={})
        for source in SCREENS:
            m = measured.get((entity, dose, source))
            flag = m["dose_match"] if m else ("missing dose row" if match else "unmatched condition")
            value = float(m["measured_pct"]) if m and m["measured_pct"] else None
            if (value is not None) != (flag in ("direct","interpolated")) or (value is not None and not math.isfinite(value)):
                raise ValueError(f"invalid response {key}, {source}")
            row["assays"][source] = dict(match=flag, response_pct=value)
        conditions.append(row)
    coverage = []
    for window in sorted({r["window"] for r in ranks}):
        cases = [r for r in conditions if r["window"] == window]
        for source in SCREENS:
            def distinct_with(flags):
                return len({r["entity"] for r in cases if r["entity"] and r["assays"][source]["match"] in flags})
            coverage.append(dict(window=window, source=source,
                mcf7_ranked_entities=len({r["chemical_entity_id"] for r in ranks if r["window"] == window}),
                atlas_drugs=len({r["key"].split("/")[1] for r in cases}), atlas_conditions=len(cases),
                matched_entities=len({r["entity"] for r in cases if r["entity"]}),
                direct=distinct_with({"direct"}), interpolated=distinct_with({"interpolated"}),
                evaluable=distinct_with({"direct","interpolated"})))
    return dict(conditions=conditions, coverage=coverage)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_dir", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    pilot, atlas, benchmark = [args.input_dir / name for name in (
        "Palbociclib_BRCA_Luminal_A_KEGG.html","Breast_Cancer_KEGG_Reversal_Atlas.html","MCF7_gate_benchmark.zip")]
    html = atlas.read_text(encoding="utf-8")
    payload = embedded_json(html)
    with ZipFile(benchmark) as archive:
        result = dict(sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (pilot,atlas,benchmark)},
                      pathways=pathway_evidence(html, payload, embedded_json(pilot.read_text(encoding="utf-8"))),
                      response=response_evidence(archive, payload))
    args.output.write_text(json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()

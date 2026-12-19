#!/usr/bin/env python3
"""Count MCF7 dose-matched outcomes in the larger LumA RNA ranking roster."""
import argparse
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
from zipfile import ZipFile

from audit_luma_kegg import archive_table, SCREENS, UNIT


def summarize(archive):
    ranks = [r for r in archive_table(archive, "ranked_rows") if r["unit"] == UNIT]
    rows = [r for r in archive_table(archive, "ranking_evaluation") if r["unit"] == UNIT]
    output = []
    for window in sorted({r["window"] for r in ranks}):
        expected = {r["chemical_entity_id"] for r in ranks if r["window"] == window}
        for screen in SCREENS:
            subset = [r for r in rows if r["window"] == window and r["source"] == screen]
            entities = {r["chemical_entity_id"] for r in subset}
            if len(subset) != len(entities) or entities != expected:
                raise ValueError(f"duplicate or mismatched roster in {screen}, {window}")
            counts = Counter()
            for r in subset:
                status = r["dose_match"]
                measured = bool(r["measured_pct"]) and math.isfinite(float(r["measured_pct"]))
                if measured != (status in {"direct", "interpolated"}):
                    raise ValueError(f"invalid response flag for {r['chemical_entity_id']}")
                counts[status] += 1
            output.append(dict(window=window, screen=screen, ranked=len(expected), dose_matches=dict(counts),
                               evaluable=counts["direct"] + counts["interpolated"]))
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("benchmark_zip", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    with ZipFile(args.benchmark_zip) as archive:
        result = {"sha256": hashlib.sha256(args.benchmark_zip.read_bytes()).hexdigest(),
                  "coverage": summarize(archive)}
    args.output.write_text(json.dumps(result, indent=2) + "\n")

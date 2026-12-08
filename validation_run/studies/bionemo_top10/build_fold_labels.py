#!/usr/bin/env python
"""GDSC1 training labels rebuilt once per fold, with the held-out block removed.

The single entity_labels_gdsc1.tsv excluded only each unit's OWN parent lines
from the reference mean and SD. That is enough to stop a label referencing
itself, but it is NOT enough to hold a fold out: when the fold holding out
block B trains on every other block, those training labels were still z-scored
against a reference containing B's cells, so B leaks into training through mu
and sd even though no B row is in the training set.

This writes one GDSC1 label file per block, each with that block's lines struck
from the reference. GDSC2 is never read here.
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import prism_guard

prism_guard.install()
prism_guard.selftest()

import blocks  # noqa: E402
import build_outcomes as bo  # noqa: E402

STUDY = Path(__file__).resolve().parent
OUT = STUDY / "outputs"
ROOT = STUDY.parents[2]


def slug(b: str) -> str:
    return re.sub(r"[^A-Za-z0-9]+", "_", b)[:80]


def main() -> None:
    (OUT / "folds").mkdir(parents=True, exist_ok=True)
    block_of, block_lines, diag = blocks.build_blocks(ROOT)
    blocks.assert_disjoint(block_lines)

    units = bo.load_units()
    W = bo.load_weights()
    units["block"] = units.parent.map(block_of)
    missing = sorted(set(units.parent[units.block.isna()]))
    assert not missing, f"parents with no block: {missing}"

    cand = pd.read_csv(OUT / "candidate_table.tsv", sep="\t", low_memory=False)
    cand_blocks = sorted({block_of[p] for p in cand.parent.dropna().unique()})

    manifest = {}
    for b in cand_blocks:
        keep = set(units.unit[units.block != b])
        lab = bo.build("gdsc1", units, W, hold_lines=frozenset(block_lines[b]),
                       keep_units=keep)
        f = OUT / f"folds/entity_labels_gdsc1_hold_{slug(b)}.tsv"
        lab.to_csv(f, sep="\t", index=False)
        manifest[b] = {
            "file": f.name,
            "held_out_lines": len(block_lines[b]),
            "training_units": int(lab.unit.nunique()),
            "labelled_rows": int(lab.obs_sel.notna().sum()),
        }
        print(f"{b[:46]:46s} held {len(block_lines[b]):4d} lines  "
              f"{lab.unit.nunique():3d} train units  "
              f"{int(lab.obs_sel.notna().sum()):6d} labels")

    (OUT / "folds/manifest.json").write_text(json.dumps(
        {"blocks": manifest, "block_diagnostics": diag}, indent=2))
    print(f"\n{len(cand_blocks)} fold label sets written")


if __name__ == "__main__":
    main()

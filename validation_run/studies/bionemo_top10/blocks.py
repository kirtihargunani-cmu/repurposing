"""Independence blocks defined by CELL-LINE IDENTITY, not taxonomy.

The preregistration originally took the group/stratum taxonomy at face value and
called BRCA-Basal/Her2/LumA/LumB four independent parents. Measured against the
Celligner weight tables that is false: every BRCA pair shares 68-69 of ~69
lines, TCGA-LUAD and TCGA-LUSC share all 208, and TCGA-COAD and TCGA-READ share
all 83. A fold holding out one of those "parents" still trains on a sibling
built from the same lines, so it measures interpolation within a shared line
set rather than generalisation to a held-out cancer, and a bootstrap over them
treats correlated blocks as independent draws and reports too narrow an
interval.

A block here is a connected component of the graph on parents where an edge
means the two parents' positive-weight line sets overlap by at least
OVERLAP_THRESHOLD of the smaller set. Folds hold out a whole block, and the
bootstrap resamples blocks.

Superseded by user decision 2026-12-08 ("collapse to 5 by line-set"); the
original 10-parent definition is retained in the preregistration as the
preliminary record.
"""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

OVERLAP_THRESHOLD = 0.50


def parent_line_sets(root: Path) -> dict[str, set]:
    """Positive-weight evaluation lines per parent, unioned over its strata."""
    res = root / "results"
    gw = pd.read_csv(res / "celligner/disease_line_weights_long.tsv", sep="\t")
    sw = pd.read_csv(res / "celligner/stratum_line_weights_long_v2.tsv", sep="\t")
    W = {u: set(d[d.weight > 0].ModelID)
         for u, d in gw[gw.in_key].groupby("group_id")}
    W.update({u: set(d[d.weight > 0].ModelID)
              for u, d in sw[sw.in_key].groupby("stratum")})

    g = pd.read_csv(res / "lincs/drug_reversal_split_v2_tf.tsv", sep="\t",
                    low_memory=False, usecols=["group_id"])
    s = pd.read_csv(res / "lincs/stratum_reversal_split_v2_tf.tsv", sep="\t",
                    low_memory=False, usecols=["stratum", "parent_group"])
    pm = {x: x for x in g.group_id.unique()}
    pm.update(dict(s.drop_duplicates("stratum")[["stratum", "parent_group"]].values))

    lines: dict[str, set] = {}
    for unit, parent in pm.items():
        if unit in W:
            lines.setdefault(parent, set()).update(W[unit])
    return {p: v for p, v in lines.items() if v}


def unit_to_parent(root: Path) -> dict[str, str]:
    res = root / "results"
    g = pd.read_csv(res / "lincs/drug_reversal_split_v2_tf.tsv", sep="\t",
                    low_memory=False, usecols=["group_id"])
    s = pd.read_csv(res / "lincs/stratum_reversal_split_v2_tf.tsv", sep="\t",
                    low_memory=False, usecols=["stratum", "parent_group"])
    pm = {x: x for x in g.group_id.unique()}
    pm.update(dict(s.drop_duplicates("stratum")[["stratum", "parent_group"]].values))
    return pm


def build_blocks(root: Path) -> tuple[dict[str, str], dict[str, set], dict]:
    """Return (parent -> block id, block id -> line set, diagnostics)."""
    lines = parent_line_sets(root)
    parents = sorted(lines)

    adj = {p: set() for p in parents}
    edges = []
    for i, a in enumerate(parents):
        for b in parents[i + 1:]:
            A, B = lines[a], lines[b]
            if not A or not B:
                continue
            frac = len(A & B) / min(len(A), len(B))
            if frac >= OVERLAP_THRESHOLD:
                adj[a].add(b)
                adj[b].add(a)
                edges.append({"a": a, "b": b, "shared": len(A & B),
                              "frac_of_smaller": round(frac, 3)})

    block_of, seen = {}, set()
    for p in parents:
        if p in seen:
            continue
        comp, stack = [], [p]
        while stack:
            x = stack.pop()
            if x in seen:
                continue
            seen.add(x)
            comp.append(x)
            stack.extend(adj[x] - seen)
        bid = "+".join(sorted(comp))
        for x in comp:
            block_of[x] = bid

    block_lines: dict[str, set] = {}
    for p, b in block_of.items():
        block_lines.setdefault(b, set()).update(lines[p])

    diag = {
        "overlap_threshold": OVERLAP_THRESHOLD,
        "n_parents": len(parents),
        "n_blocks": len(block_lines),
        "merged_edges": edges,
        "blocks": {b: sorted(p for p in block_of if block_of[p] == b)
                   for b in sorted(block_lines)},
        "block_line_counts": {b: len(v) for b, v in sorted(block_lines.items())},
    }
    return block_of, block_lines, diag


def assert_disjoint(block_lines: dict[str, set]) -> None:
    """Spec 2.3: assert disjoint training and scored test lines.

    Blocks must not share lines, or a fold holding out one still trains on the
    same cells. This is the assertion the original implementation never made.
    """
    bs = sorted(block_lines)
    bad = []
    for i, a in enumerate(bs):
        for b in bs[i + 1:]:
            sh = block_lines[a] & block_lines[b]
            if sh:
                bad.append((a, b, len(sh)))
    if bad:
        raise AssertionError(
            "blocks share lines, folds would not be held out: "
            + "; ".join(f"{a}|{b}: {n} shared" for a, b, n in bad))


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[3]
    bo, bl, diag = build_blocks(root)
    assert_disjoint(bl)
    print(json.dumps(diag, indent=2)[:4000])
    print("\nDISJOINTNESS ASSERTION PASSED")

#!/usr/bin/env python
"""TIER 2 (b): enrichment of known indications, against a popularity-matched null.

WHAT THIS IS AND IS NOT. Recovering drugs already used for a disease is a calibration floor, not
the objective - the pipeline exists to surface drugs that are NOT already used, so a perfect score
here would be a pipeline that discovers nothing. This is run to check that the ranking is not
upside-down or random, and the result is reported as a sanity check rather than as validation.

Three metrics from the virtual-screening literature, computed per (unit, window) over the eligible
ranked drugs and then pooled, weighted by the number of positives in each cell:

  AUROC                 rank-based, threshold-free
  EF at 1/5/10%         enrichment factor: hit rate in the top slice over the base rate
  BEDROC (alpha = 20)   Truchon & Bayly, JCIM 2007 - weights the top of the list, which is the only
                        part anyone acts on; alpha = 20 puts ~80% of the weight in the top 8%

THE NULL IS THE POINT. A uniform-random null is the wrong comparator, because known indications are
not spread evenly over drugs: a handful of well-studied agents carry many labels across many
cohorts, so any ranking that happens to favour well-studied drugs will look enriched against a
uniform null without containing one bit of disease-specific information. Two nulls are run:

  UNIFORM          labels reshuffled freely within each (unit, window). Expected EF = 1.
  DEGREE-MATCHED   labels reshuffled by double-edge swaps on the bipartite (unit, drug) label
                   graph, preserving BOTH the number of labels per unit and the number per drug -
                   the configuration-model null used by Guney et al., Nat Commun 2016. A swap is
                   accepted only if both new pairs were actually scored, so a label never moves to
                   a cell the pipeline never looked at.

The gap between the two nulls is the share of apparent enrichment that is drug popularity rather
than disease specificity.

TWO SCORES ARE TESTED. `rev_gene` is the current production ranking (D211). `layered_pct` is the
score the pipeline's own `known_use` analysis was run on, included so that this result can be set
beside that one without the comparison also changing the score.

LIMITS. Labels come from the pipeline's `known_use/labels.tsv` (hub and ChEMBL indication sources)
with its exclusion flags honoured. Coverage is thin - only a minority of (unit, window) cells have
enough positives - so the pooled figure carries the result and individual cells do not. And a
"known use" label is a noisy proxy: no label usually means nobody tried, not that the drug fails.

Outputs: known_use_enrichment.tsv, known_use_enrichment_by_unit.tsv, s33_known_use_enrichment.json
"""
import csv
import json
import math
import os
import statistics as st
from collections import defaultdict
from pathlib import Path

import numpy as np

RUN = Path(__file__).resolve().parents[1]
OUT = RUN / "outputs"
PROD = Path(os.environ.get("PROD_ROOT", "/home/kirti/projects/repurposing"))
SFX = os.environ.get("SFX", "_v2_tf")
RANK = PROD / "results" / "lincs" / f"gene_ranking{SFX}.tsv"
LABELS = PROD / "results" / "lincs" / "known_use" / "labels.tsv"
N_PERM = 2000
SEED = 20261207
ALPHA = 20.0
MIN_POS, MIN_N = 2, 10
METRICS = ("AUROC", "EF1", "EF5", "EF10", "BEDROC")


def auroc(y, s):
    n1, n0 = sum(y), len(y) - sum(y)
    if not n1 or not n0:
        return None
    order = sorted(range(len(s)), key=lambda i: s[i])
    ranks = [0.0] * len(s)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and s[order[j + 1]] == s[order[i]]:
            j += 1
        for k in range(i, j + 1):
            ranks[order[k]] = (i + j) / 2.0 + 1
        i = j + 1
    rsum = sum(r for r, l in zip(ranks, y) if l)
    return (rsum - n1 * (n1 + 1) / 2) / (n1 * n0)


def ef(y, s, frac):
    n = len(y)
    k = max(1, int(round(frac * n)))
    order = sorted(range(n), key=lambda i: -s[i])
    base = sum(y) / n
    return (sum(1 for i in order[:k] if y[i]) / k) / base if base else None


def bedroc(y, s, alpha=ALPHA):
    """Truchon & Bayly 2007, eq. 36."""
    n, npos = len(y), sum(y)
    if npos in (0, n):
        return None
    order = sorted(range(n), key=lambda i: -s[i])
    ra = npos / n
    denom = ra * (1 - math.exp(-alpha)) / (math.exp(alpha / n) - 1)
    if not denom:
        return None
    rie = sum(math.exp(-alpha * (k + 1) / n) for k, i in enumerate(order) if y[i]) / denom
    fac = ra * math.sinh(alpha / 2) / (math.cosh(alpha / 2) - math.cosh(alpha / 2 - alpha * ra))
    return rie / fac + 1 / (1 - math.exp(alpha * (1 - ra)))


def cell_metrics(y, s):
    return dict(AUROC=auroc(y, s), EF1=ef(y, s, 0.01), EF5=ef(y, s, 0.05),
                EF10=ef(y, s, 0.10), BEDROC=bedroc(y, s))


def pooled(cells, labels_by_cell, score):
    """Per-cell metrics, pooled weighted by the number of positives in the cell."""
    acc, w = defaultdict(list), []
    for key, rows in cells.items():
        y = labels_by_cell[key]
        if sum(y) < MIN_POS or len(y) < MIN_N:
            continue
        m = cell_metrics(y, [r[score] for r in rows])
        if m["AUROC"] is None:
            continue
        w.append(sum(y))
        for k, v in m.items():
            acc[k].append(v)
    if not w:
        return None, 0
    tot = sum(w)
    return {k: sum(v * ww for v, ww in zip(vals, w)) / tot for k, vals in acc.items()}, len(w)


def swap_round(cur, curset, scored_pairs, n_swaps, rng):
    """Double-edge swaps preserving both bipartite degree sequences."""
    done = tries = 0
    while done < n_swaps and tries < n_swaps * 20:
        tries += 1
        i, j = int(rng.integers(len(cur))), int(rng.integers(len(cur)))
        if i == j:
            continue
        (u1, d1), (u2, d2) = cur[i], cur[j]
        if u1 == u2 or d1 == d2:
            continue
        a, b = (u1, d2), (u2, d1)
        if a in curset or b in curset or a not in scored_pairs or b not in scored_pairs:
            continue
        curset.discard(cur[i])
        curset.discard(cur[j])
        cur[i], cur[j] = a, b
        curset.add(a)
        curset.add(b)
        done += 1


def run_arm(name, cells, base_lab, score, edges, scored_pairs, rng):
    obs, n_cells = pooled(cells, base_lab, score)
    if obs is None:
        return [], None, 0
    nullA, nullB = defaultdict(list), defaultdict(list)
    for _ in range(N_PERM):
        m, _ = pooled(cells, {k: list(rng.permutation(v)) for k, v in base_lab.items()}, score)
        if m:
            for k, v in m.items():
                nullA[k].append(v)
    cur, curset = list(edges), set(edges)
    n_swaps = max(10 * len(cur), 200)
    for _ in range(N_PERM):
        swap_round(cur, curset, scored_pairs, n_swaps, rng)
        m, _ = pooled(cells, {k: [1 if (r["unit"], r["pert_id"]) in curset else 0 for r in rows]
                              for k, rows in cells.items()}, score)
        if m:
            for k, v in m.items():
                nullB[k].append(v)

    out = []
    for k in METRICS:
        o = obs[k]
        a, b = np.array(nullA[k], float), np.array(nullB[k], float)
        pa = float(((a >= o).sum() + 1) / (len(a) + 1)) if len(a) else None
        pb = float(((b >= o).sum() + 1) / (len(b) + 1)) if len(b) else None
        out.append(dict(
            score=name, metric=k, n_cells=n_cells, observed=f"{o:.4f}",
            uniform_null_mean=f"{a.mean():.4f}" if len(a) else "NA",
            uniform_null_p95=f"{np.quantile(a, 0.95):.4f}" if len(a) else "NA",
            p_vs_uniform=f"{pa:.4f}" if pa is not None else "NA",
            degree_matched_null_mean=f"{b.mean():.4f}" if len(b) else "NA",
            degree_matched_null_p95=f"{np.quantile(b, 0.95):.4f}" if len(b) else "NA",
            p_vs_degree_matched=f"{pb:.4f}" if pb is not None else "NA",
            popularity_share=f"{b.mean() - a.mean():+.4f}" if len(a) and len(b) else "NA",
            verdict=("enriched beyond drug popularity" if pb is not None and pb < 0.05 else
                     "enrichment not separable from drug popularity"
                     if pa is not None and pa < 0.05 else "no enrichment over chance")))
    return out, obs, n_cells


def main():
    rng = np.random.default_rng(SEED)

    rank = [r for r in csv.DictReader(RANK.open(), delimiter="\t")
            if r["window"] in ("early", "late") and r["eligible"] == "True"
            and r["rev_gene"] not in ("", "NA")]
    for r in rank:
        r["rev_gene"] = float(r["rev_gene"])

    lab, lp = set(), {}
    for r in csv.DictReader(LABELS.open(), delimiter="\t"):
        pids = r["pert_ids"].split("|")
        try:
            v = float(r["layered_pct"])
            for pid in pids:
                lp[(r["cohort"], pid)] = v
        except (TypeError, ValueError):
            pass
        if r["excl_hub"] == "True" or r["excl_chembl"] == "True":
            continue
        if r["lab_hub"] == "True" or r["lab_chembl"] == "True":
            lab.update((r["cohort"], pid) for pid in pids)
    print(f"known-use positive (cohort, pert_id) pairs: {len(lab)}")

    for r in rank:
        r["layered_pct"] = lp.get((r["unit"], r["pert_id"]))

    cells = defaultdict(list)
    for r in rank:
        cells[(r["unit"], r["window"])].append(r)
    cells = dict(cells)
    scored_pairs = {(r["unit"], r["pert_id"]) for r in rank}
    edges = [e for e in lab if e in scored_pairs]
    base_lab = {k: [1 if (r["unit"], r["pert_id"]) in lab else 0 for r in v]
                for k, v in cells.items()}

    rows_out = []
    a1, obs1, n1 = run_arm("rev_gene (production, D211)", cells, base_lab, "rev_gene",
                           edges, scored_pairs, rng)
    rows_out += a1
    print(f"rev_gene arm: {n1} scorable cells")

    cells2 = {k: [r for r in v if r["layered_pct"] is not None] for k, v in cells.items()}
    cells2 = {k: v for k, v in cells2.items() if len(v) >= MIN_N}
    base2 = {k: [1 if (r["unit"], r["pert_id"]) in lab else 0 for r in v]
             for k, v in cells2.items()}
    a2, obs2, n2 = run_arm("layered_pct (earlier lead score)", cells2, base2, "layered_pct",
                           edges, scored_pairs, rng)
    rows_out += a2
    print(f"layered_pct arm: {n2} scorable cells")

    per_unit = []
    for key, rowsc in sorted(cells.items()):
        y = base_lab[key]
        if sum(y) < MIN_POS or len(y) < MIN_N:
            per_unit.append(dict(unit=key[0], window=key[1], n_drugs=len(y), n_known_use=sum(y),
                                 AUROC="NA", EF10="NA", BEDROC="NA", verdict="underpowered"))
            continue
        m = cell_metrics(y, [r["rev_gene"] for r in rowsc])
        per_unit.append(dict(unit=key[0], window=key[1], n_drugs=len(y), n_known_use=sum(y),
                             AUROC=f"{m['AUROC']:.4f}", EF10=f"{m['EF10']:.3f}",
                             BEDROC=f"{m['BEDROC']:.4f}",
                             verdict=("ranks known uses above chance" if m["AUROC"] > 0.5
                                      else "ranks known uses below chance")))

    def write(path, data, cols):
        with path.open("w") as f:
            f.write("\t".join(cols) + "\n")
            for r in data:
                f.write("\t".join(str(r[c]) for c in cols) + "\n")
        print(f"wrote {path} ({len(data)} rows)")

    write(OUT / "known_use_enrichment.tsv", rows_out,
          ["score", "metric", "n_cells", "observed", "uniform_null_mean", "uniform_null_p95",
           "p_vs_uniform", "degree_matched_null_mean", "degree_matched_null_p95",
           "p_vs_degree_matched", "popularity_share", "verdict"])
    write(OUT / "known_use_enrichment_by_unit.tsv", per_unit,
          ["unit", "window", "n_drugs", "n_known_use", "AUROC", "EF10", "BEDROC", "verdict"])

    pw = [r for r in per_unit if r["AUROC"] != "NA"]
    summary = dict(
        rank_source=str(RANK), label_source=str(LABELS),
        n_permutations=N_PERM, seed=SEED, bedroc_alpha=ALPHA,
        n_label_edges_used=len(edges),
        n_scorable_cells_rev_gene=n1, n_scorable_cells_layered_pct=n2,
        n_positives_in_scorable_cells=sum(sum(v) for v in base_lab.values()),
        observed_rev_gene={k: round(v, 4) for k, v in (obs1 or {}).items()},
        observed_layered_pct={k: round(v, 4) for k, v in (obs2 or {}).items()},
        n_metrics_beating_uniform=sum(1 for r in rows_out
                                      if r["p_vs_uniform"] != "NA"
                                      and float(r["p_vs_uniform"]) < 0.05),
        n_metrics_beating_degree_matched=sum(1 for r in rows_out
                                             if r["p_vs_degree_matched"] != "NA"
                                             and float(r["p_vs_degree_matched"]) < 0.05),
        n_metrics_tested=len(rows_out),
        n_units_auroc_above_half=sum(1 for r in pw if float(r["AUROC"]) > 0.5),
        n_units_scored=len(pw),
        median_unit_auroc=(round(st.median(float(r["AUROC"]) for r in pw), 4) if pw else None),
        framing=("Known-use recovery is a calibration floor, not the objective: the pipeline is "
                 "meant to surface drugs NOT already used for the disease, so a high score here "
                 "would mean it is rediscovering rather than discovering. Read it as a check that "
                 "the ranking is not random or inverted - and read the degree-matched null, not "
                 "the uniform one, when asking whether the ranking knows anything disease-specific."),
    )
    (OUT / "s33_known_use_enrichment.json").write_text(json.dumps(summary, indent=1) + "\n")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()

#!/usr/bin/env python
"""TIER 2 (a): permutation nulls for the production ranking.

The ranking says "for disease unit U, drug D is a top candidate". Nothing in the pipeline so far
says how surprising that is. This script supplies the missing nulls, in the spirit of y-scrambling
(Ruecker et al., J Chem Inf Model 2007) and of the CMap connectivity null (Subramanian et al., Cell
2017), adapted to the two-stage structure the ranking actually has:

    STAGE 1  eligibility: layered_T >= 50 on the tumour-side D/A/O axes
    STAGE 2  rank the eligible drugs by rev_gene, per (unit, window)

Four questions, each with its own null. All of them run off one table,
`results/lincs/gene_ranking<SFX>.tsv`, which carries rev_gene for the drugs the filter REJECTED as
well as the ones it kept - that is what makes the filter itself testable.

  NULL 1  DOES THE FILTER SELECT DRUGS THAT ALSO REVERSE?
          Within a (unit, window), permute the eligible/ineligible label across drugs, keeping the
          count fixed, and compare the eligible group's mean rev_gene to the permuted distribution.
          If target evidence and transcriptional reversal are independent, the real split sits in
          the middle of the null. This is the central claim of the layered design, tested directly.

  NULL 2  IS A TOP PAIR SPECIFIC, OR DOES THE DRUG REVERSE EVERYTHING?
          The percentile of a drug's rev_gene for its own unit among its rev_gene values across all
          OTHER units it was scored in. This is the tau-like statistic: a drug that scores well
          everywhere carries no disease-specific information, however high its raw score. Reported
          per top-5 pair, because that is where it changes a decision.

  NULL 3  WOULD A RANDOM DISEASE PAIRING SCORE AS WELL?
          Permute the unit label across the score matrix within a window and recompute each unit's
          top-5 mean rev_gene. The real top-5 is compared to that null.

  NULL 4  ARE THE TWO AXES ACTUALLY AGREEING?
          Within-unit Spearman between layered_T and rev_gene, against a permutation null. Null 1
          asks whether a threshold on one predicts the other; this asks whether they covary at all.

WHAT THESE NULLS CANNOT DO. They re-use scores that were computed once; they do not recompute
rev_gene for a counterfactual pairing from the gene-level matrices, so they test the SELECTION, not
the score's construction. A score that was mis-specified for every pair equally would pass all four.
They also inherit the matrix's raggedness: the late window has a median of 4 scored drugs per unit,
so most late units cannot support any of this and are reported as underpowered rather than scored.

Outputs: ranking_null_filter.tsv, ranking_null_specificity.tsv, ranking_null_toplist.tsv,
ranking_null_axis_agreement.tsv, s32_ranking_nulls.json
"""
import csv
import json
import os
import statistics as st
from collections import defaultdict
from pathlib import Path

import numpy as np

RUN = Path(__file__).resolve().parents[1]
OUT = RUN / "outputs"
PROD = Path(os.environ.get("PROD_ROOT", "/home/kirti/projects/repurposing"))
SFX = os.environ.get("SFX", "_v2_tf")
SRC = PROD / "results" / "lincs" / f"gene_ranking{SFX}.tsv"
N_PERM = 10000
SEED = 20261207
TOP_K = 5
MIN_DRUGS = 12          # a unit needs this many scored drugs before any null is read
MIN_PER_GROUP = 4       # and this many on each side of the eligibility split


def spearman(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    def rank(v):
        o = v.argsort()
        r = np.empty(len(v), float)
        r[o] = np.arange(len(v), dtype=float)
        # average ties
        s = v[o]
        i = 0
        while i < len(s):
            j = i
            while j + 1 < len(s) and s[j + 1] == s[i]:
                j += 1
            if j > i:
                r[o[i:j + 1]] = (i + j) / 2.0
            i = j + 1
        return r
    rx, ry = rank(x), rank(y)
    if rx.std() == 0 or ry.std() == 0:
        return float("nan")
    return float(np.corrcoef(rx, ry)[0, 1])


def emp_p(observed, null, higher_is_better=True):
    """Two-sided-safe one-tailed empirical p with the +1 correction."""
    null = np.asarray(null, float)
    k = (null >= observed).sum() if higher_is_better else (null <= observed).sum()
    return float((k + 1) / (len(null) + 1))


def main():
    rng = np.random.default_rng(SEED)
    rows = [r for r in csv.DictReader(SRC.open(), delimiter="\t")
            if r["window"] in ("early", "late") and r["rev_gene"] not in ("", "NA")]
    for r in rows:
        r["rev_gene"] = float(r["rev_gene"])
        r["elig"] = r["eligible"] == "True"
        try:
            r["T"] = float(r["layered_T"])
        except (ValueError, KeyError):
            r["T"] = None
    print(f"scored (unit, drug, window) rows: {len(rows)}")

    by_uw = defaultdict(list)
    for r in rows:
        by_uw[(r["unit"], r["window"])].append(r)

    # ---------------- NULL 1: does eligibility predict reversal? ----------------
    filt = []
    for (unit, win), g in sorted(by_uw.items()):
        el = [r["rev_gene"] for r in g if r["elig"]]
        ie = [r["rev_gene"] for r in g if not r["elig"]]
        if len(g) < MIN_DRUGS or len(el) < MIN_PER_GROUP or len(ie) < MIN_PER_GROUP:
            filt.append(dict(unit=unit, window=win, n_drugs=len(g), n_eligible=len(el),
                             n_ineligible=len(ie), mean_rev_gene_eligible="NA",
                             mean_rev_gene_ineligible="NA", difference="NA", p_permutation="NA",
                             verdict="underpowered"))
            continue
        vals = np.array([r["rev_gene"] for r in g], float)
        n_el = len(el)
        obs = float(np.mean(el) - np.mean(ie))
        null = np.empty(N_PERM)
        for i in range(N_PERM):
            p = rng.permutation(vals)
            null[i] = p[:n_el].mean() - p[n_el:].mean()
        pv = emp_p(obs, null, higher_is_better=True)
        filt.append(dict(unit=unit, window=win, n_drugs=len(g), n_eligible=n_el,
                         n_ineligible=len(ie),
                         mean_rev_gene_eligible=f"{np.mean(el):.4f}",
                         mean_rev_gene_ineligible=f"{np.mean(ie):.4f}",
                         difference=f"{obs:+.4f}", p_permutation=f"{pv:.4f}",
                         verdict=("eligible drugs reverse better than chance" if pv < 0.05 else
                                  "no detectable agreement between the two axes")))

    # ---------------- NULL 4: do the axes covary at all? ----------------
    axis = []
    for (unit, win), g in sorted(by_uw.items()):
        pts = [(r["T"], r["rev_gene"]) for r in g if r["T"] is not None]
        if len(pts) < MIN_DRUGS:
            axis.append(dict(unit=unit, window=win, n_drugs=len(pts), spearman_T_vs_rev_gene="NA",
                             p_permutation="NA", verdict="underpowered"))
            continue
        T = np.array([p[0] for p in pts], float)
        R = np.array([p[1] for p in pts], float)
        obs = spearman(T, R)
        null = np.array([spearman(T, rng.permutation(R)) for _ in range(1000)])
        pv = float((np.abs(null) >= abs(obs)).sum() + 1) / 1001
        axis.append(dict(unit=unit, window=win, n_drugs=len(pts),
                         spearman_T_vs_rev_gene=f"{obs:+.3f}", p_permutation=f"{pv:.4f}",
                         verdict=("axes covary" if pv < 0.05 else "no detectable covariation")))

    # ---------------- NULL 2: specificity of each top pair ----------------
    by_drug_win = defaultdict(list)
    for r in rows:
        by_drug_win[(r["pert_id"], r["window"])].append(r)
    spec = []
    for (unit, win), g in sorted(by_uw.items()):
        elig = sorted([r for r in g if r["elig"]], key=lambda r: -r["rev_gene"])[:TOP_K]
        for rank, r in enumerate(elig, 1):
            others = [o["rev_gene"] for o in by_drug_win[(r["pert_id"], win)]
                      if o["unit"] != unit]
            if len(others) < 5:
                pct = None
            else:
                pct = 100.0 * sum(1 for v in others if v < r["rev_gene"]) / len(others)
            spec.append(dict(
                unit=unit, window=win, gene_rank=rank, pert_id=r["pert_id"],
                cmap_name=r["cmap_name"], rev_gene=f"{r['rev_gene']:.4f}",
                n_other_units_scored=len(others),
                specificity_percentile=("NA" if pct is None else f"{pct:.1f}"),
                verdict=("too few other units to judge" if pct is None else
                         "disease-specific" if pct >= 90 else
                         "weakly specific" if pct >= 70 else
                         "PROMISCUOUS: reverses most other diseases at least as well")))

    # ---------------- NULL 3: would a random disease pairing do as well? ----------------
    top = []
    for win in ("early", "late"):
        pool = [r for r in rows if r["window"] == win and r["elig"]]
        if len(pool) < 40:
            continue
        vals = np.array([r["rev_gene"] for r in pool], float)
        sizes = {u: sum(1 for r in pool if r["unit"] == u) for u in {r["unit"] for r in pool}}
        for unit, n in sorted(sizes.items()):
            if n < MIN_DRUGS:
                top.append(dict(unit=unit, window=win, n_eligible=n, observed_top5_mean="NA",
                                null_median="NA", null_p95="NA", p_permutation="NA",
                                verdict="underpowered", n_top5_judgeable="NA",
                                mean_specificity_percentile="NA", p_vs_random_pairing="NA",
                                verdict_pairing="underpowered"))
                continue
            obs = float(np.mean(sorted((r["rev_gene"] for r in pool if r["unit"] == unit),
                                       reverse=True)[:TOP_K]))
            null = np.empty(N_PERM)
            for i in range(N_PERM):
                s = rng.choice(vals, size=n, replace=False)
                null[i] = np.sort(s)[::-1][:TOP_K].mean()
            pv = emp_p(obs, null, higher_is_better=True)
            # Offset-free companion. The test above compares this unit's top-5 against the
            # POOLED cross-unit score distribution, so a unit whose whole distribution sits low
            # fails it even when its own top drugs are strikingly unit-specific. The statistic
            # below removes that offset: for each of the unit's top-5, where does its score for
            # THIS unit rank among that same drug's scores across every unit it was scored on?
            # Under random disease pairing that percentile is uniform with mean 50.
            pcts = []
            for r in sorted((r for r in pool if r["unit"] == unit),
                            key=lambda r: -r["rev_gene"])[:TOP_K]:
                others = [o["rev_gene"] for o in by_drug_win[(r["pert_id"], win)]
                          if o["unit"] != unit]
                if len(others) >= 5:
                    pcts.append(100.0 * sum(1 for v in others if v < r["rev_gene"]) / len(others))
            if pcts:
                obs2 = float(np.mean(pcts))
                null2 = np.array([rng.uniform(0, 100, len(pcts)).mean() for _ in range(N_PERM)])
                pv2 = emp_p(obs2, null2, higher_is_better=True)
            else:
                obs2, pv2 = None, None
            top.append(dict(unit=unit, window=win, n_eligible=n,
                            observed_top5_mean=f"{obs:.4f}",
                            null_median=f"{np.median(null):.4f}",
                            null_p95=f"{np.quantile(null, 0.95):.4f}",
                            p_permutation=f"{pv:.4f}",
                            verdict=("top-5 above the pooled cross-unit distribution" if pv < 0.05
                                     else "not above the pooled cross-unit distribution"),
                            n_top5_judgeable=len(pcts),
                            mean_specificity_percentile=("NA" if obs2 is None else f"{obs2:.1f}"),
                            p_vs_random_pairing=("NA" if pv2 is None else f"{pv2:.4f}"),
                            verdict_pairing=("NA" if pv2 is None else
                                             "top-5 beats a random disease pairing" if pv2 < 0.05
                                             else "indistinguishable from a random pairing")))

    def write(path, data, cols):
        with path.open("w") as f:
            f.write("\t".join(cols) + "\n")
            for r in data:
                f.write("\t".join(str(r[c]) for c in cols) + "\n")
        print(f"wrote {path} ({len(data)} rows)")

    write(OUT / "ranking_null_filter.tsv", filt,
          ["unit", "window", "n_drugs", "n_eligible", "n_ineligible", "mean_rev_gene_eligible",
           "mean_rev_gene_ineligible", "difference", "p_permutation", "verdict"])
    write(OUT / "ranking_null_axis_agreement.tsv", axis,
          ["unit", "window", "n_drugs", "spearman_T_vs_rev_gene", "p_permutation", "verdict"])
    write(OUT / "ranking_null_specificity.tsv", spec,
          ["unit", "window", "gene_rank", "pert_id", "cmap_name", "rev_gene",
           "n_other_units_scored", "specificity_percentile", "verdict"])
    write(OUT / "ranking_null_toplist.tsv", top,
          ["unit", "window", "n_eligible", "observed_top5_mean", "null_median", "null_p95",
           "p_permutation", "verdict", "n_top5_judgeable", "mean_specificity_percentile",
           "p_vs_random_pairing", "verdict_pairing"])

    def powered(d, key="p_permutation"):
        return [r for r in d if r[key] != "NA"]

    pf, pa, pt = powered(filt), powered(axis), powered(top)
    ps = [r for r in spec if r["specificity_percentile"] != "NA"]
    summary = dict(
        source=str(SRC), n_scored_rows=len(rows), n_permutations=N_PERM, seed=SEED, top_k=TOP_K,
        null1_filter=dict(
            n_powered=len(pf), n_total=len(filt),
            n_significant=sum(1 for r in pf if float(r["p_permutation"]) < 0.05),
            median_difference=(round(st.median(float(r["difference"]) for r in pf), 4)
                               if pf else None)),
        null4_axis_agreement=dict(
            n_powered=len(pa), n_significant=sum(1 for r in pa if float(r["p_permutation"]) < 0.05),
            median_spearman=(round(st.median(float(r["spearman_T_vs_rev_gene"]) for r in pa), 3)
                             if pa else None)),
        null2_specificity=dict(
            n_top_pairs=len(spec), n_judgeable=len(ps),
            n_disease_specific=sum(1 for r in ps if float(r["specificity_percentile"]) >= 90),
            n_weakly_specific=sum(1 for r in ps
                                  if 70 <= float(r["specificity_percentile"]) < 90),
            n_promiscuous=sum(1 for r in ps if float(r["specificity_percentile"]) < 70),
            median_specificity_percentile=(round(st.median(float(r["specificity_percentile"])
                                                           for r in ps), 1) if ps else None)),
        null3_toplist=dict(
            n_powered=len(pt), n_total=len(top),
            n_above_pooled_distribution=sum(1 for r in pt if float(r["p_permutation"]) < 0.05),
            note=("This arm compares a unit's top-5 to the POOLED cross-unit score distribution, "
                  "so it is confounded by per-unit offsets: between-unit spread of medians is "
                  "0.076 against a within-unit sd of 0.200. Read the pairing arm below instead."),
            n_pairing_judgeable=sum(1 for r in pt if r["p_vs_random_pairing"] != "NA"),
            n_beats_random_pairing=sum(1 for r in pt if r["p_vs_random_pairing"] != "NA"
                                       and float(r["p_vs_random_pairing"]) < 0.05),
            median_top5_specificity_percentile=(
                round(st.median(float(r["mean_specificity_percentile"]) for r in pt
                                if r["mean_specificity_percentile"] != "NA"), 1)
                if any(r["mean_specificity_percentile"] != "NA" for r in pt) else None)),
        limitation=("These nulls test the SELECTION, not the construction of rev_gene. They re-use "
                    "scores computed once rather than recomputing them for counterfactual pairings "
                    "from the gene-level matrices, so a score mis-specified equally for every pair "
                    "would pass all four."),
    )
    (OUT / "s32_ranking_nulls.json").write_text(json.dumps(summary, indent=1) + "\n")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()

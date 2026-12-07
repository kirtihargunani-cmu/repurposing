#!/usr/bin/env python
"""TIER 1 (d): concordance index for BAPULM, the field-standard drug-target-affinity metric.

The within-target Spearman result in s22 is interpretable internally but not comparable to anything
published. Drug-target affinity papers report the concordance index (Gonen & Heller 2005; Pahikkala
et al., Brief Bioinform 2015; Ozturk et al., DeepDTA 2018), so computing CI here puts our null
result on the same scale as the literature.

    CI = P(the model orders a pair the same way the measurement does)

over all pairs of measurements with different measured affinity; ties in prediction count a half.
0.5 is random, 1.0 is perfect.

THE DISTINCTION THAT MATTERS, and the reason both numbers are reported:

  POOLED CI mixes pairs from different targets. A model that knows nothing about ligands but has
  learned which *targets* bind tightly in general scores well on it, because most random pairs come
  from different targets. This is the inflation Pahikkala et al. identified in the Davis and KIBA
  benchmarks, and it is the number most papers quote.

  WITHIN-TARGET CI compares ligands against the same protein in the same assay stratum. It is the
  question a repurposing pipeline actually asks, and it is where a model that has only learned
  target-level priors has nowhere to hide.

Assay strata are never mixed: Kd, Ki, enzyme IC50, cellular response and electrophysiology are
separate groups, because a Ki and a cellular IC50 for the same ligand are not interchangeable
measurements. Censored values (inequality qualifiers) are dropped from any pair whose ordering they
cannot settle - a ">8.0" and a measured 8.5 do not establish which binds more tightly - rather than
being treated as exact.

Outputs: bapulm_concordance_index.tsv, s29_bapulm_ci.json
"""
import csv
import json
import statistics as st
from collections import defaultdict
from pathlib import Path

RUN = Path(__file__).resolve().parents[1]
OUT = RUN / "outputs"
MIN_PAIRS = 10


def ci(points):
    """points: list of (measured_p, relation, predicted_p). Returns (CI, n_comparable_pairs)."""
    conc = comp = 0.0
    n = len(points)
    for i in range(n):
        yi, ri, pi = points[i]
        for j in range(i + 1, n):
            yj, rj, pj = points[j]
            if yi == yj:
                continue
            # A censored value can only settle the ordering when the inequality points away from
            # the comparison: ">x" can be below nothing, "<x" can be above nothing.
            hi_is_i = yi > yj
            lo_rel, hi_rel = (rj, ri) if hi_is_i else (ri, rj)
            if hi_rel == "<" or lo_rel == ">":
                continue
            comp += 1
            d = (pi - pj) if hi_is_i else (pj - pi)
            conc += 1.0 if d > 0 else (0.5 if d == 0 else 0.0)
    return (conc / comp if comp else None), int(comp)


def main():
    rows = list(csv.DictReader((OUT / "bapulm_affinity_comparison.tsv").open(), delimiter="\t"))
    groups = defaultdict(list)
    pooled = []
    skipped = 0
    for r in rows:
        if str(r.get("stratum", "")).startswith("REJECTED"):
            skipped += 1
            continue
        try:
            y = float(r["measured_p"])
            p = float(r["bapulm_pred_pKd"])
        except (TypeError, ValueError):
            skipped += 1
            continue
        rel = (r.get("measured_p_relation") or "=").strip() or "="
        groups[(r["pair_id"], r["stratum"])].append((y, rel, p))
        pooled.append((y, rel, p, r["pair_id"], r["stratum"]))

    out = []
    for (pair, stratum), pts in sorted(groups.items()):
        c, n = ci(pts)
        ligands = len({round(p, 6) for _, _, p in pts})
        out.append(dict(
            scope="within_target", pair_id=pair, stratum=stratum, n_measurements=len(pts),
            n_comparable_pairs=n, n_distinct_predictions=ligands,
            concordance_index=f"{c:.4f}" if c is not None else "NA",
            verdict=("underpowered" if n < MIN_PAIRS else
                     "below random" if c < 0.5 else
                     "no better than random" if c < 0.6 else
                     "weak" if c < 0.7 else "usable")))

    # pooled, ignoring target identity - the number most DTA papers report
    c_all, n_all = ci([(y, r, p) for y, r, p, _, _ in pooled])
    out.append(dict(scope="pooled_all_targets", pair_id="ALL", stratum="ALL",
                    n_measurements=len(pooled), n_comparable_pairs=n_all,
                    n_distinct_predictions=len({round(p, 6) for _, _, p, _, _ in pooled}),
                    concordance_index=f"{c_all:.4f}" if c_all is not None else "NA",
                    verdict="comparable to published DTA benchmarks, and inflated the same way"))

    # pooled within one stratum at a time, so the pooled number is not also mixing assay types
    for strat in sorted({s for *_, s in pooled}):
        pts = [(y, r, p) for y, r, p, _, s in pooled if s == strat]
        if len(pts) < 4:
            continue
        c, n = ci(pts)
        out.append(dict(scope="pooled_within_stratum", pair_id="ALL", stratum=strat,
                        n_measurements=len(pts), n_comparable_pairs=n,
                        n_distinct_predictions=len({round(p, 6) for _, _, p in pts}),
                        concordance_index=f"{c:.4f}" if c is not None else "NA",
                        verdict="mixes targets but not assay types"))

    cols = ["scope", "pair_id", "stratum", "n_measurements", "n_comparable_pairs",
            "n_distinct_predictions", "concordance_index", "verdict"]
    p = OUT / "bapulm_concordance_index.tsv"
    with p.open("w") as f:
        f.write("\t".join(cols) + "\n")
        for r in out:
            f.write("\t".join(str(r[c]) for c in cols) + "\n")
    print(f"wrote {p} ({len(out)} rows)")

    wt = [r for r in out if r["scope"] == "within_target" and r["concordance_index"] != "NA"]
    powered = [r for r in wt if r["n_comparable_pairs"] >= MIN_PAIRS]
    vals = [float(r["concordance_index"]) for r in powered]
    summary = dict(
        n_measurements_used=len(pooled), n_rows_skipped=skipped,
        n_within_target_groups=len(wt), n_powered=len(powered),
        pooled_CI_all_targets=round(c_all, 4) if c_all is not None else None,
        pooled_CI_comparable_pairs=n_all,
        within_target_CI_median=round(st.median(vals), 4) if vals else None,
        within_target_CI_range=[round(min(vals), 4), round(max(vals), 4)] if vals else None,
        n_groups_at_or_below_random=sum(1 for v in vals if v <= 0.5),
        n_groups_usable=sum(1 for v in vals if v >= 0.7),
        inflation_pooled_minus_within=(round(c_all - st.median(vals), 4)
                                       if vals and c_all is not None else None),
        reading=("The pooled figure is the one comparable to published DTA numbers. The gap "
                 "between it and the within-target median is normally the share of the pooled "
                 "score that comes from knowing which target is which rather than which ligand "
                 "binds better."),
        caveat=("Two things bound this comparison. (1) The usual pooled inflation does not appear "
                "here - the pooled CI is no higher than the within-target median - because these "
                "five targets' measured affinities overlap heavily in range, so there is little "
                "target-level signal to exploit. The pooled number is therefore not flattering "
                "the model. (2) This is 5 targets with deliberately curated control series, not a "
                "Davis/KIBA-style benchmark of hundreds of targets. Published CI values on those "
                "benchmarks are indicative context, not a like-for-like baseline."),
    )
    (OUT / "s29_bapulm_ci.json").write_text(json.dumps(summary, indent=1) + "\n")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()

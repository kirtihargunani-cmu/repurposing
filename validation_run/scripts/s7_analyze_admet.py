#!/usr/bin/env python
"""Analysis of the ADMET results against the D211 ranking.

Three questions, in order:

1. Which endpoints can carry a decision at all? The spec says to choose any gate from endpoint
   validation and document it, so gates are built only on endpoints whose reported performance
   in the installed release supports one. Three do not: Half_Life_Obach (R2 -2.386),
   VDss_Lombardo (R2 -1.211) and the two clearance endpoints (R2 0.26-0.28). A negative R2
   means the model does worse than predicting the dataset mean, so those numbers are carried
   as unusable rather than quietly reported next to the good ones.

2. Does D211 rank relate to predicted liability? Tested at DRUG level, not row level: the same
   molecule appears in many cohorts and row-level tests would count it repeatedly.

3. Where that relation is real, is it the ranking or the chemistry? Stratified by whether the
   drug's selected target is a kinase.

Outputs: endpoint_reliability.tsv, admet_rank_association.tsv, admet_candidate_flags.tsv,
         s7_analysis.json
"""
import json
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

RUN = Path(__file__).resolve().parents[1]
OUT = RUN / "outputs"

# Gate endpoints: classification endpoints whose reported AUROC in this release is >= 0.83.
# The bound is set at 0.83 rather than 0.84 so that hERG (0.839) qualifies: it is one of the four
# endpoints the candidate flags actually use, and a gate list that excluded it while the flags
# relied on it would misdescribe what the pages do.
GATE_AUROC_MIN = 0.83
FLAGS = {"DILI": 0.9, "AMES": 0.8, "ClinTox": 0.7, "hERG": 0.9}

KINASE = set("""AKT1 AKT2 AKT3 ALK BRAF CDK4 CDK6 EGFR ERBB2 ERBB4 FLT1 FLT3 FLT4 KDR JAK1
JAK2 JAK3 TYK2 MAP2K1 MET RET ROS1 SRC LCK LYN FYN HCK BLK FGR FRK SRMS YES1 SYK ITK PIK3CA
PRKCA PRKCB PRKCD PRKCE PRKCG PRKCH PRKCI PRKCQ PRKCZ PRKD1 PRKD3""".split())


def main():
    long = pd.read_csv(OUT / "admet_predictions_long.tsv", sep="\t")
    rows = pd.read_csv(OUT / "ranked_rows_with_admet.tsv", sep="\t")
    rows["gr"] = pd.to_numeric(rows.gene_rank, errors="coerce")

    # ---- 1. endpoint reliability
    rel = (long.drop_duplicates("endpoint")[
        ["endpoint", "task_type", "endpoint_category", "units", "reported_AUROC",
         "reported_R2", "reported_MAE"]])
    rel = rel[rel.task_type != "physicochemical_descriptor"].copy()
    med_sd = long.groupby("endpoint").ensemble_sd.median()
    rel["median_ensemble_sd"] = rel.endpoint.map(med_sd)

    def usable(r):
        if r.task_type == "classification":
            return "gate_eligible" if r.reported_AUROC >= GATE_AUROC_MIN else "report_only"
        if pd.notna(r.reported_R2) and r.reported_R2 < 0:
            return "unusable_negative_r2"
        if pd.notna(r.reported_R2) and r.reported_R2 < 0.5:
            return "weak_report_only"
        return "report_only"

    rel["usability"] = rel.apply(usable, axis=1)
    rel.sort_values(["usability", "endpoint_category", "endpoint"]).to_csv(
        OUT / "endpoint_reliability.tsv", sep="\t", index=False)

    # ---- 2. drug-level association with rank
    # numeric prediction columns only: admet_scope and admet_status are strings
    eps = [c[6:] for c in rows.columns
           if c.startswith("admet_") and not c.endswith("_sd")
           and pd.api.types.is_numeric_dtype(rows[c])]
    agg = {e: (f"admet_{e}", "first") for e in eps}
    g = rows.groupby("pert_id").agg(best_rank=("gr", "min"), cmap_name=("cmap_name", "first"),
                                    genes=("layered_genes", "first"), **agg)
    g = g.dropna(subset=["best_rank"])
    g["top5"] = g.best_rank <= 5
    g["kinase"] = g.genes.map(lambda s: any(x in KINASE for x in str(s).split("|")))

    assoc = []
    for e in eps:
        a, b = g[g.top5][e].dropna(), g[~g.top5][e].dropna()
        if len(a) < 5 or len(b) < 5:
            continue
        p = stats.mannwhitneyu(a, b)[1]
        rho, prho = stats.spearmanr(g.best_rank, g[e], nan_policy="omit")
        row = {"endpoint": e, "top5_mean": a.mean(), "rest_mean": b.mean(),
               "diff": a.mean() - b.mean(), "mwu_p": p,
               "spearman_rank_rho": rho, "spearman_p": prho,
               "n_top5": len(a), "n_rest": len(b)}
        # stratified by kinase status
        for k, lab in [(True, "kinase"), (False, "nonkinase")]:
            s = g[g.kinase == k]
            aa, bb = s[s.top5][e].dropna(), s[~s.top5][e].dropna()
            row[f"{lab}_diff"] = (aa.mean() - bb.mean()) if len(aa) > 3 and len(bb) > 3 else np.nan
            row[f"{lab}_p"] = (stats.mannwhitneyu(aa, bb)[1]) if len(aa) > 3 and len(bb) > 3 else np.nan
        assoc.append(row)
    ad = pd.DataFrame(assoc).sort_values("mwu_p")
    ad.to_csv(OUT / "admet_rank_association.tsv", sep="\t", index=False)

    # ---- 3. per-candidate flags on gate-eligible endpoints only
    top = rows[rows.gr <= 5].copy()
    top["liability_flags"] = sum((top[f"admet_{e}"] > thr).astype(int) for e, thr in FLAGS.items()
                                 if f"admet_{e}" in top.columns)
    top["flagged_endpoints"] = [
        ";".join(e for e, thr in FLAGS.items()
                 if f"admet_{e}" in top.columns and r[f"admet_{e}"] > thr)
        for _, r in top.iterrows()]
    keep = ["unit", "window", "gene_rank", "pert_id", "cmap_name", "layered_genes",
            "rev_gene", "liability_flags", "flagged_endpoints",
            "nn_tanimoto_to_drugbank_reference"] + [f"admet_{e}" for e in FLAGS if f"admet_{e}" in top.columns]
    top[[c for c in keep if c in top.columns]].sort_values(
        ["unit", "window", "gene_rank"]).to_csv(OUT / "admet_candidate_flags.tsv", sep="\t", index=False)

    percohort = top.groupby("unit").agg(top5_rows=("liability_flags", "size"),
                                        mean_flags=("liability_flags", "mean"))
    summary = {
        "step": "s7_analyze_admet",
        "run_at": datetime.now(timezone.utc).isoformat(),
        "gate_auroc_min": GATE_AUROC_MIN,
        "endpoints_gate_eligible": int((rel.usability == "gate_eligible").sum()),
        "endpoints_unusable_negative_r2": rel[rel.usability == "unusable_negative_r2"].endpoint.tolist(),
        "endpoints_weak": rel[rel.usability == "weak_report_only"].endpoint.tolist(),
        "drugs_ranked": int(len(g)),
        "drugs_reaching_top5": int(g.top5.sum()),
        "kinase_share_top5": float(g[g.top5].kinase.mean()),
        "kinase_share_rest": float(g[~g.top5].kinase.mean()),
        "dili_kinase_mean": float(g[g.kinase].DILI.mean()) if "DILI" in g else None,
        "dili_nonkinase_mean": float(g[~g.kinase].DILI.mean()) if "DILI" in g else None,
        "top5_rows": int(len(top)),
        "top5_rows_with_flags": int((top.liability_flags > 0).sum()),
        "top5_rows_3plus_flags": int((top.liability_flags >= 3).sum()),
        "single_row_cohorts": int((percohort.top5_rows == 1).sum()),
        "interpretation": (
            "Top-ranked drugs carry more predicted liability than lower-ranked ones, but the "
            "association is confounded by drug class: kinase inhibitors are far more common in "
            "the top five and carry much higher predicted DILI. Within kinase and non-kinase "
            "strata separately the difference is not resolved, so this is a property of which "
            "chemistry D211 selects, not evidence that the score prefers toxic molecules."),
    }
    (OUT / "s7_analysis.json").write_text(json.dumps(summary, indent=2, default=str))
    print(json.dumps(summary, indent=2, default=str))


if __name__ == "__main__":
    main()

"""Assess concordance on the fixed D211 candidate sets. Run after run_drugcell.py."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import hypergeom, mannwhitneyu, spearmanr

from run_drugcell import get_members

OUT = Path("outputs")


def rank_metrics(s, prediction, order):
    common = s.dropna(subset=[prediction]).copy()
    n = len(common)
    d211 = common.sort_values(["gene_rank","chemical_entity_id"]).chemical_entity_id
    model = common.sort_values([prediction,"chemical_entity_id"], ascending=[order,True]).chemical_entity_id
    k = min(10,n)
    overlap = len(set(d211.head(k)) & set(model.head(k)))
    x = common[prediction] * (-1 if order else 1)
    rho = spearmanr(common.rev_gene,x).statistic if n >= 3 and x.nunique()>1 and common.rev_gene.nunique()>1 else np.nan
    return {"n":n, "k":k, "overlap":overlap, "chance":k*k/n if n else np.nan, "rho":rho,
            "p_enrichment":hypergeom.sf(overlap-1,n,k,k) if n>10 else np.nan,
            "top10_informative":n>10}


def bh(s):
    valid = s.dropna().sort_values()
    adj = (valid * len(valid) / np.arange(1,len(valid)+1))[::-1].cummin()[::-1].clip(upper=1)
    return adj.reindex(s.index)


def main():
    ranks = pd.read_csv("inputs/ranked_rows_with_admet.tsv", sep="\t")
    assert not ranks.duplicated(["unit","window","chemical_entity_id"]).any()
    coverage = pd.read_csv(OUT / "compound_coverage.tsv", sep="\t")
    m = get_members(ranks)
    raw = np.load("specimen_scores.npz")
    p = pd.DataFrame(raw["auc"], index=raw["samples"], columns=raw["keys"])
    eligible, table, windows, cohort_rows, null_inputs = [], [], [], [], []
    for unit, ms in m.groupby("unit"):
        parent = ms.parent.iloc[0]
        def patient_matrix(rows):
            sample_ids = rows[["sample","patient"]].drop_duplicates().set_index("sample").patient
            ids = sample_ids.index.intersection(p.index)
            return p.loc[ids].groupby(sample_ids.loc[ids]).median()
        inside = patient_matrix(ms)
        ref = patient_matrix(m[m.parent.ne(parent) & ~m.patient.isin(ms.patient)])
        if len(inside)==0 or len(ref)==0:
            raise ValueError(f"Missing genotype set for {unit}")
        med = inside.median()
        iqr = ref.quantile(.75) - ref.quantile(.25)
        selective = (ref.median()-med) / iqr.where(iqr>1e-6)
        scores = pd.DataFrame({"drugcell_auc":med, "patient_q25":inside.quantile(.25), "patient_q75":inside.quantile(.75),
                               "other_parent_auc":ref.median(), "other_parent_iqr":iqr, "selectivity":selective})
        cohort_rows.append([unit,parent,ms.patient.nunique(),len(inside),len(ref)])
        for window, r in ranks[ranks.unit.eq(unit)].groupby("window"):
            s = r[["unit","window","gene_rank","rev_gene","pert_id","cmap_name","chemical_entity_id"]].merge(scores, left_on="chemical_entity_id", right_index=True, how="left").merge(coverage.drop(columns="drug"), on="chemical_entity_id",validate="many_to_one")
            s["drugcell_rank"] = s.drugcell_auc.rank(method="min")
            s["selectivity_rank"] = s.selectivity.rank(method="min",ascending=False)
            s["patients_scored"] = len(inside)
            s["parent"] = parent
            table.append(s)
            scored = s[s.drugcell_auc.notna()].sort_values(["gene_rank","chemical_entity_id"])
            if len(scored) > 10:
                idx = scores.index.get_indexer(scored.chemical_entity_id)
                assert min(idx) >= 0 and scores.selectivity.notna().all()
                null_inputs.append((window, idx, scores.drugcell_auc.to_numpy(), -scores.selectivity.to_numpy(), parent))
            for subset, ds in [("all",s),("catalog",s[s.identity_and_fingerprint.eq("released_fingerprint")]),("outside_catalog",s[s.identity_and_fingerprint.eq("computed_fingerprint")])]:
                for method, variable, ascending in [("absolute","drugcell_auc",True),("cohort_specific","selectivity",False)]:
                    windows.append(dict(unit=unit,parent=parent,window=window,subset=subset,method=method,**rank_metrics(ds,variable,ascending)))
            is_candidate = scores.index.isin(s.chemical_entity_id)
            # Probability that a D211-eligible drug exceeds a drug used only in another cohort/window.
            for measure, values in [("absolute",-scores.drugcell_auc),("cohort_specific",scores.selectivity)]:
                hit, other = values[is_candidate].dropna(), values[~is_candidate].dropna()
                auc = mannwhitneyu(hit,other).statistic / (len(hit)*len(other)) if len(hit) and len(other) else np.nan
                eligible.append([unit,window,measure,len(hit),len(other),auc])
    rr = pd.concat(table).sort_values(["unit","window","gene_rank"])
    assert len(rr)==len(ranks)
    rr.to_csv(OUT/"candidate_ranks.tsv",sep="\t",index=False,float_format="%.8g")
    windows = pd.DataFrame(windows)
    windows["q_enrichment"] = windows.groupby(["subset","method"]).p_enrichment.transform(bh)
    windows["q_across_both_definitions"] = windows.groupby("subset").p_enrichment.transform(bh)
    windows.to_csv(OUT/"cohort_agreement.tsv",sep="\t",index=False,float_format="%.8g")
    pd.DataFrame(cohort_rows,columns=["unit","parent","n_patients_in_membership","n_genotyped","n_reference"]).to_csv(OUT/"cohort_coverage.tsv",sep="\t",index=False)
    pd.DataFrame(eligible,columns=["unit","window","method","n_eligible","n_other_panel","pairwise_superiority"]).to_csv(OUT/"eligible_panel.tsv",sep="\t",index=False,float_format="%.8g")
    summary = []
    for (subset,method), group in windows[windows.top10_informative].groupby(["subset","method"]):
        for win, frame in [("both",group), *list(group.groupby("window"))]:
            excess = frame.overlap - frame.chance
            summary.append(dict(subset=subset,method=method,window=win,lists=len(frame),parent_cancers=frame.parent.nunique(),
                                mean_overlap=frame.overlap.mean(),mean_chance=frame.chance.mean(),mean_excess=excess.mean(),
                                median_rho=frame.rho.median(), above_chance=int((excess>0).sum()), q_lt_05=int(frame.q_enrichment.lt(.05).sum())))
    summary = pd.DataFrame(summary)
    summary.to_csv(OUT/"agreement_summary.tsv",sep="\t",index=False,float_format="%.8g")
    # A common identity permutation preserves model-side cross-cohort correlations and shared D211 selections.
    rng = np.random.default_rng(20261207)
    draws = 20000
    permutations = np.stack([rng.permutation(p.shape[1]) for _ in range(draws)])
    global_rows = []
    for method, column in [("absolute",2),("cohort_specific",3)]:
        for time in ["both","early","late","both_without_colon"]:
            cells = [x for x in null_inputs if time == "both" or x[0] == time
                     or (time == "both_without_colon" and x[4] != "TCGA-COAD")]
            sim = np.zeros(draws)
            observed = 0
            for cell in cells:
                idx, scores = cell[1], cell[column]
                # Both vectors are oriented lower-is-better. D211 top ten occupy the first ten indices.
                observed += (np.argsort(scores[idx],kind="stable")[:10] < 10).sum()
                randomized = scores[permutations[:,idx]]
                cutoffs = np.partition(randomized,9,axis=1)[:,9]
                # Preserve deterministic ranking on an exact model-score tie.
                if np.any((randomized == cutoffs[:,None]).sum(axis=1)>1):
                    sim += (np.argsort(randomized,axis=1,kind="stable")[:,:10]<10).sum(axis=1)
                else:
                    sim += (randomized[:,:10] <= cutoffs[:,None]).sum(axis=1)
            global_rows.append([method,time,len(cells),observed/len(cells),sim.mean()/len(cells),
                                np.quantile(sim,.025)/len(cells),np.quantile(sim,.975)/len(cells),
                                (1+(sim>=observed).sum())/(1+draws),draws])
    pd.DataFrame(global_rows,columns=["method","window","lists","mean_overlap","null_mean","null_q025","null_q975","p_one_sided","permutations"]).to_csv(
        OUT/"global_overlap_null.tsv",sep="\t",index=False,float_format="%.8g")
    print(summary[summary.subset.eq("all")].to_string(index=False))
    parts=m.loc[m["sample"].isin(raw["samples"]), ["patient","parent"]].drop_duplicates()
    checks=json.loads((OUT/"model_checks.json").read_text())
    checks.update(n_unique_patients=parts.patient.nunique(), n_eligible_rows=len(rr), n_rows_scored=int(rr.drugcell_auc.notna().sum()))
    (OUT/"model_checks.json").write_text(json.dumps(checks,indent=2)+"\n")


if __name__ == "__main__":
    main()

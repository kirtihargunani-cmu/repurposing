"""Verify evaluated outputs, calculate paired scaffold-bootstrap intervals, and join predictions."""
from pathlib import Path
import json
import numpy as np,pandas as pd
from sklearn.metrics import roc_auc_score,average_precision_score,mean_absolute_error
from scipy.stats import spearmanr
ROOT=Path(__file__).resolve().parents[1];P=ROOT/'results'
PR={'cyp2c9_veith','cyp2d6_veith','cyp3a4_veith','cyp2c9_substrate_carbonmangels','cyp3a4_substrate_carbonmangels'}
RANK={'half_life_obach','vdss_lombardo','clearance_hepatocyte_az','clearance_microsome_az'}
def main():
    m=pd.read_csv(P/'head_metrics.tsv',sep='\t');pred=pd.read_csv(P/'head_test_predictions.tsv',sep='\t').fillna('')
    assert len(m)==66 and m.endpoint.nunique()==22
    rows=[];rng=np.random.default_rng(42)
    for ep,g in m.groupby('endpoint'):
        a=g[g.model=='minimol_frozen'].iloc[0];b=g[g.model=='morgan_chiral'].iloc[0]
        classification=pd.notna(a.auroc)
        metric='auprc' if ep in PR else 'auroc' if classification else 'spearman' if ep in RANK else 'mae'
        sign=-1 if metric=='mae' else 1
        x=pred[(pred.endpoint==ep)&(pred.model=='minimol_frozen')].reset_index(drop=True)
        z=pred[(pred.endpoint==ep)&(pred.model=='morgan_chiral')].reset_index(drop=True)
        assert x.full_key.equals(z.full_key) and x.y_true.equals(z.y_true)
        groups=[np.asarray(ids,dtype=int) for ids in x.groupby('scaffold',dropna=False).groups.values()]
        vals=[]
        def f(y,p):
            return roc_auc_score(y,p) if metric=='auroc' else average_precision_score(y,p) if metric=='auprc' else spearmanr(y,p).statistic if metric=='spearman' else mean_absolute_error(y,p)
        for _ in range(200):
            ids=np.concatenate([groups[i] for i in rng.integers(0,len(groups),len(groups))]); yy=x.y_true.iloc[ids].to_numpy(float)
            if classification and len(np.unique(yy))<2:continue
            score=sign*(f(yy,x.prediction.iloc[ids].to_numpy(float))-f(yy,z.prediction.iloc[ids].to_numpy(float)))
            if np.isfinite(score):vals.append(score)
        lo,hi=np.quantile(vals,[.025,.975])
        rows.append(dict(endpoint=ep,metric=metric,minimol=float(a[metric]),morgan=float(b[metric]),difference_favoring_minimol=sign*float(a[metric]-b[metric]),bootstrap_low=lo,bootstrap_high=hi,
                         interpretation='MiniMol better in this test' if lo>0 else 'Morgan better in this test' if hi<0 else 'uncertain difference',
                         n_test=int(a.n_test),minimol_mae=a.mae,minimol_r2=a.r2,morgan_mae=b.mae,morgan_r2=b.r2))
    c=pd.DataFrame(rows);c.to_csv(P/'comparison.tsv',sep='\t',index=False)
    q=pd.read_csv(P/'drug_endpoint_predictions.tsv',sep='\t');assert len(q)==277*22*2
    assert np.isfinite(q.prediction).all() and not q.duplicated(['chemical_entity_id','endpoint','model']).any()
    small=q[q.model=='minimol_frozen'];wide=small.pivot(index='chemical_entity_id',columns='endpoint',values='prediction').add_prefix('minimol_')
    orig=pd.read_csv(ROOT.parents[2]/'validation_run/outputs/ranked_rows_with_admet.tsv',sep='\t')
    joined=orig.merge(wide,left_on='chemical_entity_id',right_index=True,how='left',validate='many_to_one')
    assert len(joined)==1497 and joined[orig.columns].equals(orig)
    assert joined[list(wide.columns)].notna().all().all()
    joined['minimol_status']='exploratory_uncalibrated_not_a_gate'
    joined.to_csv(P/'ranked_rows_with_minimol.tsv',sep='\t',index=False)
    a=json.loads((P/'input_audit.json').read_text());d=pd.read_csv(P/'experimental_label_matches.tsv',sep='\t');exact=d[d.match_type=='exact_full_inchikey']
    summary={'coverage':{k:v for k,v in a.items() if k!='manifest'}, 'test_point_estimate_wins':int((c.difference_favoring_minimol>0).sum()),
             'scaffold_bootstrap_95_interval_excludes_zero_for_minimol':int((c.bootstrap_low>0).sum()),'scaffold_bootstrap_95_interval_excludes_zero_for_morgan':int((c.bootstrap_high<0).sum()),
             'bootstrap_replicates':200,'multiple_testing_adjusted':False,'exact_entity_endpoint_label_combinations':len(exact[['chemical_entity_id','endpoint']].drop_duplicates()),
             'exact_entity_endpoint_groups_with_multiple_distinct_labels':int((exact.groupby(['chemical_entity_id','endpoint']).Y.nunique()>1).sum()),
             'trained_heads':44,'minimol_entity_endpoint_predictions':len(small),'joined_ranked_rows':len(joined),'production_changed':False}
    (P/'evaluation_summary.json').write_text(json.dumps(summary,indent=2))
    print(c.to_string(index=False));print(json.dumps(summary,indent=2))
if __name__=='__main__':main()

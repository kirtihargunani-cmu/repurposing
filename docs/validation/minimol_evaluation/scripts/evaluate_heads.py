"""Frozen-feature evaluation on a pinned TDC archive; not a MiniMol leaderboard reproduction.

Models: standardized frozen MiniMol vs chiral Morgan radius-2 bits, both with
regularized linear endpoint heads. One fixed official outer test set; grouped
scaffold validation chooses regularization. No test-guided selection. Continuous
positive targets use log10; PPBR uses logit(percent/100). Classifier outputs remain
uncalibrated. All drug predictions are exploratory and carry training-overlap flags.
"""
import os
os.environ.setdefault('OMP_NUM_THREADS','2')
os.environ.setdefault('OPENBLAS_NUM_THREADS','2')
from pathlib import Path
import json,time, warnings
import numpy as np
import pandas as pd
from scipy.special import expit,logit
from scipy.stats import spearmanr
from sklearn.model_selection import GroupShuffleSplit
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.linear_model import Ridge,LogisticRegression
from sklearn.metrics import mean_absolute_error, r2_score, mean_squared_error, roc_auc_score, average_precision_score, brier_score_loss, f1_score, precision_score, recall_score
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator
import joblib

ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'results';MODELS=ROOT/'models';MODELS.mkdir(exist_ok=True)
RDLogger.DisableLog('rdApp.*')
CLS={'ames','bbb_martins','bioavailability_ma','cyp2c9_substrate_carbonmangels','cyp2c9_veith','cyp2d6_substrate_carbonmangels','cyp2d6_veith','cyp3a4_substrate_carbonmangels','cyp3a4_veith','dili','herg','hia_hou','pgp_broccatelli'}
POS={'half_life_obach','vdss_lombardo','clearance_hepatocyte_az','clearance_microsome_az'}

def transform(y,ep):
    if ep in POS:return np.log10(y)
    if ep=='ppbr_az':return logit(np.clip(y/100,1e-5,1-1e-5))
    return y
def inverse(y,ep):
    if ep in POS:return np.power(10.,y)
    if ep=='ppbr_az':return 100*expit(y)
    return y
def predict(model,x,ep):
    return model.predict_proba(x)[:,1] if ep in CLS else inverse(model.predict(x),ep)
def metrics(y,p,ep):
    if ep in CLS:
        return dict(auroc=roc_auc_score(y,p),auprc=average_precision_score(y,p),brier=brier_score_loss(y,p),
                    f1_at_05=f1_score(y,p>=.5,zero_division=0),precision_at_05=precision_score(y,p>=.5,zero_division=0),recall_at_05=recall_score(y,p>=.5,zero_division=0))
    return dict(mae=mean_absolute_error(y,p),rmse=np.sqrt(mean_squared_error(y,p)),r2=r2_score(y,p),spearman=float(spearmanr(y,p).statistic),
                invalid_fraction=float(np.mean((p<0)|((p>100) if ep=='ppbr_az' else False))) if ep in POS|{'ppbr_az'} else 0.)

def main():
    t=time.time();data=pd.read_csv(OUT/'benchmark_records.tsv',sep='\t').fillna('')
    rows=pd.read_csv(OUT/'benchmark_embeddings_rows.tsv',sep='\t');emb=np.load(OUT/'benchmark_embeddings.npy');assert len(rows)==len(emb)
    idx={s:i for i,s in enumerate(rows.smiles)}
    entities=pd.read_csv(OUT/'entity_audit.tsv',sep='\t').fillna('');queryemb=np.load(OUT/'drug_embeddings.npy')
    assert list(entities.smiles)==list(pd.read_csv(OUT/'drug_embeddings_rows.tsv',sep='\t').smiles)
    gen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048,includeChirality=True)
    fps=np.array([gen.GetFingerprintAsNumPy(Chem.MolFromSmiles(s)) for s in rows.smiles],dtype=np.float32)
    queryfps=np.array([gen.GetFingerprintAsNumPy(Chem.MolFromSmiles(s)) for s in entities.smiles],dtype=np.float32)
    allmetrics=[];allpred=[];querypred=[];design=[]
    for ep,g in data.groupby('endpoint',sort=True):
        good=g.full_key.ne('') & g.Drug.isin(idx)
        g=g[good].copy();g['feature_index']=g.Drug.map(idx).astype(int)
        g=g[np.isfinite(emb[g.feature_index]).all(axis=1)]
        tr=g[g.split=='train_val'].copy();te=g[g.split=='test'].copy()
        # Exclude train-side connectivity overlap with official test, retaining test population.
        leaks=tr.connectivity_key.isin(te.connectivity_key);removed=int(leaks.sum());tr=tr[~leaks].reset_index(drop=True)
        # Fixed split by Bemis-Murcko scaffold, grouping every acyclic molecule together.
        fitids,validids=next(GroupShuffleSplit(n_splits=1,test_size=.2,random_state=42).split(tr,groups=tr.scaffold.replace('','ACYCLIC')))
        y=tr.Y.astype(float).to_numpy();yt=te.Y.astype(float).to_numpy();fit,valid=tr.iloc[fitids],tr.iloc[validids]
        assert not set(fit.scaffold)&set(valid.scaffold)
        design.append(dict(endpoint=ep,train_rows=len(tr),validation_rows=len(valid),test_rows=len(te),train_connectivity_overlap_removed=removed,
                           transform='log10' if ep in POS else 'logit_fraction' if ep=='ppbr_az' else 'none',
                           train_positive_fraction=float(np.mean(y)) if ep in CLS else None))
        for family,X,Xq in [('minimol_frozen',emb,queryemb),('morgan_chiral',fps,queryfps)]:
            Xt=X[tr.feature_index];Xtest=X[te.feature_index]
            candidates=[]
            grid=[.01,.1,1.] if ep in CLS else [1.,10.,100.]
            for value in grid:
                est=LogisticRegression(C=value,solver='liblinear',max_iter=2000,random_state=42) if ep in CLS else Ridge(alpha=value,solver='lsqr')
                model=make_pipeline(StandardScaler(),est)
                model.fit(Xt[fitids],transform(y[fitids],ep))
                pv=predict(model,Xt[validids],ep)
                score=(average_precision_score(y[validids],pv) if ep.endswith('_veith') else roc_auc_score(y[validids],pv)) if ep in CLS else -mean_absolute_error(y[validids],pv)
                candidates.append((score,value,model))
            best=max(candidates,key=lambda a:a[0]);model=best[2];model.fit(Xt,transform(y,ep))
            p=predict(model,Xtest,ep);pq=predict(model,Xq,ep)
            m=metrics(yt,p,ep);m.update(endpoint=ep,model=family,regularization=best[1],validation_score=best[0],n_test=len(te))
            allmetrics.append(m)
            allpred.extend(dict(endpoint=ep,model=family,drug_id=row.Drug_ID,full_key=row.full_key,scaffold=row.scaffold,y_true=float(yy),prediction=float(pp)) for (_,row),yy,pp in zip(te.iterrows(),yt,p))
            joblib.dump({'model':model,'endpoint':ep,'transform':design[-1]['transform'],'status':'exploratory','feature_family':family},MODELS/(ep+'__'+family+'.joblib'))
            for (_,entity),pp in zip(entities.iterrows(),pq):
                querypred.append(dict(endpoint=ep,model=family,chemical_entity_id=entity.chemical_entity_id,cmap_names=entity.cmap_names,prediction=float(pp),
                                  exact_in_head_training=entity.full_key in set(tr.full_key),connectivity_in_head_training=entity.connectivity_key in set(tr.connectivity_key),
                                  exact_in_benchmark_test=entity.full_key in set(te.full_key),pretraining_exposure='not_resolved',uncertainty='not_calibrated',status='exploratory_not_a_gate'))
            print(ep,family,json.dumps(m),flush=True)
        null=np.full(len(te),float(y.mean() if ep in CLS else np.median(y)))
        nm=metrics(yt,null,ep);nm.update(endpoint=ep,model='constant_training_baseline',n_test=len(te));allmetrics.append(nm)
        pd.DataFrame(allmetrics).to_csv(OUT/'head_metrics.tsv',sep='\t',index=False)
        pd.DataFrame(allpred).to_csv(OUT/'head_test_predictions.tsv',sep='\t',index=False)
        pd.DataFrame(querypred).to_csv(OUT/'drug_endpoint_predictions.tsv',sep='\t',index=False)
        pd.DataFrame(design).to_csv(OUT/'evaluation_design.tsv',sep='\t',index=False)
    (OUT/'head_run.json').write_text(json.dumps({'elapsed_seconds':time.time()-t,'endpoints':len(design),'seed':42,'outer_split':'archived official TDC test','validation':'one scaffold-group split of train_val; test overlap removed from train','calibration':'not performed','published_model_reproduction':False},indent=2))

if __name__=='__main__':main()

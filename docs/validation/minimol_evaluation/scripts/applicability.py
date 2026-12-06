"""Training-set chemical similarity is a diagnostic, not a calibrated confidence score."""
from pathlib import Path
import pandas as pd
import numpy as np
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import rdFingerprintGenerator
ROOT=Path(__file__).resolve().parents[1]; P=ROOT/'results'
RDLogger.DisableLog('rdApp.*')
gen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048,includeChirality=True)
q=pd.read_csv(P/'entity_audit.tsv',sep='\t').fillna('')
d=pd.read_csv(P/'benchmark_records.tsv',sep='\t').fillna('')
cache={}
def fp(s):
    if s not in cache: cache[s]=gen.GetFingerprint(Chem.MolFromSmiles(s))
    return cache[s]
out=[]
for ep,g in d.groupby('endpoint'):
    g=g[g.full_key.ne('')]
    te=g[g.split=='test']; tr=g[(g.split=='train_val')&~g.connectivity_key.isin(te.connectivity_key)].drop_duplicates('full_key').reset_index(drop=True)
    fps=[fp(s) for s in tr.Drug]
    keys=tr.full_key.to_numpy()
    for r in q.itertuples():
        sim=np.asarray(DataStructs.BulkTanimotoSimilarity(fp(r.smiles),fps))
        i=int(sim.argmax())
        j=int(np.where(keys!=r.full_key,sim,-1).argmax())
        out.append(dict(chemical_entity_id=r.chemical_entity_id,endpoint=ep,nearest_training_tanimoto=sim[i],nearest_training_key=tr.full_key.iloc[i],nearest_nonidentical_training_tanimoto=sim[j],nearest_nonidentical_key=tr.full_key.iloc[j],confidence_interpretation='diagnostic_only_not_calibrated'))
pd.DataFrame(out).to_csv(P/'chemical_applicability.tsv',sep='\t',index=False)
print('Saved',len(out),'entity–endpoint training similarity diagnostics')

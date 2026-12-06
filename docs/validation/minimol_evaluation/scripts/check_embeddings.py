from pathlib import Path
import os
ROOT=Path(__file__).resolve().parents[1]
os.environ.setdefault('XDG_CACHE_HOME',str(ROOT/'cache'))
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'cache/matplotlib'))
os.environ.setdefault('OMP_NUM_THREADS','2')
import numpy as np,pandas as pd,torch,json,hashlib,time
from rdkit import Chem
from minimol import Minimol
import minimol
torch.set_num_threads(2);torch.manual_seed(42);np.random.seed(42)
m=Minimol(batch_size=32);m.datamodule.featurization_n_jobs=2
e=pd.read_csv(ROOT/'results/entity_audit.tsv',sep='\t')
saved=np.load(ROOT/'results/drug_embeddings.npy')
def embed(s):
    with torch.inference_mode():return torch.stack(m(s)).cpu().numpy()
x=embed(e.smiles.head(8).tolist());x2=embed(e.smiles.head(8).tolist())
pair=embed(['F[C@H](Cl)Br','F[C@@H](Cl)Br'])
can=embed([Chem.MolToSmiles(Chem.MolFromSmiles(s),canonical=True,isomericSmiles=True) for s in e.smiles.head(8)])
root=Path(minimol.__file__).parent
weights=root/'ckpts/minimol_v1/state_dict.pth'
z={'repeat_max_abs':float(np.max(abs(x-x2))), 'saved_vs_new_max_abs':float(np.max(abs(x-saved[:8]))),
   'canonical_smiles_max_abs':float(np.max(abs(x-can))), 'simple_enantiomer_max_abs':float(np.max(abs(pair[0]-pair[1]))),
   'weight_sha256':hashlib.sha256(weights.read_bytes()).hexdigest(),'weight_bytes':weights.stat().st_size}
out=[]
for name,g in e.groupby('cmap_names'):
    if len(g)<2:continue
    for i in range(len(g)):
        for j in range(i):
            a,b=g.index[i],g.index[j];v=saved[a];w=saved[b]
            out.append({'name':name,'entity_a':e.loc[a,'chemical_entity_id'],'entity_b':e.loc[b,'chemical_entity_id'],'cosine':float(v@w/(np.linalg.norm(v)*np.linalg.norm(w))), 'max_abs':float(np.max(abs(v-w)))})
pd.DataFrame(out).to_csv(ROOT/'results/same_name_embedding_comparisons.tsv',sep='\t',index=False)
(ROOT/'results/embedding_checks.json').write_text(json.dumps(z,indent=2));print(json.dumps(z,indent=2))

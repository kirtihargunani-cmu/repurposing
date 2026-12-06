"""Cache frozen MiniMol embeddings; preserve order and isolate failures by row."""
import os
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
os.environ.setdefault('XDG_CACHE_HOME',str(ROOT/'cache'))
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'cache/matplotlib'))
os.environ.setdefault('OMP_NUM_THREADS','2')
import argparse,json,time,hashlib,random
import numpy as np
import pandas as pd
import torch
from minimol import Minimol

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',required=True);ap.add_argument('--smiles-col',default='smiles');ap.add_argument('--prefix',required=True);ap.add_argument('--batch-size',type=int,default=32)
    a=ap.parse_args();d=pd.read_csv(a.input,sep='\t' if str(a.input).endswith('.tsv') else ',');smiles=d[a.smiles_col].tolist()
    out=Path(a.prefix);out.parent.mkdir(exist_ok=True,parents=True)
    torch.set_num_threads(2);torch.manual_seed(42);np.random.seed(42);random.seed(42)
    m=Minimol(batch_size=a.batch_size)
    m.datamodule.featurization_n_jobs=2
    t=time.time(); x=np.full((len(d),512),np.nan,dtype=np.float32);errors=[]
    for start in range(0,len(d),a.batch_size):
        batch=smiles[start:start+a.batch_size]
        try:
            with torch.inference_mode(): z=torch.stack(m(batch)).detach().cpu().numpy()
            assert z.shape==(len(batch),512) and np.isfinite(z).all()
            x[start:start+len(batch)]=z
        except Exception as exc:
            for j,s in enumerate(batch,start):
                try:
                    with torch.inference_mode(): z=torch.stack(m([s])).detach().cpu().numpy()
                    assert z.shape==(1,512) and np.isfinite(z).all()
                    x[j]=z[0]
                except Exception as e:errors.append({'row':j,'error':repr(e)})
        np.save(str(out)+'.npy',x)
        print(f'PROGRESS {min(start+len(batch),len(d))}/{len(d)} elapsed={time.time()-t:.1f}s failures={len(errors)}',flush=True)
    d.to_csv(str(out)+'_rows.tsv',sep='\t',index=False)
    record={'rows':len(d),'dimensions':512,'seconds':time.time()-t,'finite_rows':int(np.isfinite(x).all(axis=1).sum()),'errors':errors,'device':'cpu','torch':torch.__version__,'seed':42,'input_sha256':hashlib.sha256(Path(a.input).read_bytes()).hexdigest()}
    Path(str(out)+'_run.json').write_text(json.dumps(record,indent=2))

if __name__=='__main__':main()

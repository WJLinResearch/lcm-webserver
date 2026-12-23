import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
from pathlib import Path
import sys,json,hashlib,datetime,pickle
import numpy as np,pandas as pd
from scipy.stats import rankdata
ROOT=Path(__file__).resolve().parents[1];PROJECT=ROOT.parent;R=ROOT/'results';D=ROOT/'data';CFG=json.loads((ROOT/'config/protocol.json').read_text())
sys.path.insert(0,str(PROJECT/'unified_fingerprints_20261130/scripts'))
from profiles import all_profiles,estimate,restricted
from features import extract,structural_grid,vector,compare,IDS,CFG as QCFG,species_edges
from core import properties

def objects():
 p=D/'existing_profiles.pkl'
 if p.exists():return pickle.loads(p.read_bytes())
 v=all_profiles();p.write_bytes(pickle.dumps(v));return v

def freeze():
 files=[ROOT/'config/protocol.json']+[ROOT/'scripts'/p for p in ['common.py','proxy.py','run_summary.py','reproducibility.py','transport.py','drug.py']]
 pins={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in files if p.exists()}
 f=ROOT/'config/freeze.json'
 if f.exists():assert json.loads(f.read_text())['files']==pins,'Frozen methods changed'
 else:f.write_text(json.dumps(dict(files=pins,utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),status='before new proxy/reproducibility/transport outcomes; old sources development'),indent=2))

def sub(o,qi,ci):
 out=dict(o);ix=list(qi)+[o['nq']+i for i in ci];out['parents']={k:v[ix] for k,v in o['parents'].items()};out['mols']={k:v[ix] for k,v in o['mols'].items()};out['nq']=len(qi);out['nc']=len(ci);out['qn']=[o['qn'][i] for i in qi];out['cn']=[o['cn'][i] for i in ci]
 for key,indices in [('batch_q',qi),('batch_c',ci)]:
  if key in o:out[key]=[o[key][i] for i in indices]
 return out

def partitions(o,seed):
 if o.get('summary_only') or min(o['nq'],o['nc'])<2:return None
 def choose(names,batches=None):
  chosen=[]
  for batch in sorted(set(batches)) if batches else [None]:
   ix=[i for i,n in enumerate(names) if batches is None or batches[i]==batch]
   if len(ix)<2:return None
   ix.sort(key=lambda i:hashlib.sha256(f'{o["source"]}|{seed}|{names[i]}'.encode()).hexdigest());chosen+=ix[:len(ix)//2]
  return sorted(chosen)
 qi=choose(o['qn'],o.get('batch_q'));ci=qi if o['paired'] else choose(o['cn'],o.get('batch_c'))
 if qi is None or ci is None:return None
 qj=[i for i in range(o['nq']) if i not in qi];cj=[i for i in range(o['nc']) if i not in ci]
 assert set(o['qn'][i] for i in qi).isdisjoint(o['qn'][i] for i in qj)
 assert set(o['cn'][i] for i in ci).isdisjoint(o['cn'][i] for i in cj)
 return sub(o,qi,ci),sub(o,qj,cj)

def fixed_panel(o,keys,molecular=False):
 if molecular:return restricted(o,keys)
 out=dict(o)
 if o.get('summary_only'):out['summary']={k:o['summary'][k] for k in keys};return out
 out['parents']={k:o['parents'][k] for k in keys};out['mols']={k:v for k,v in o['mols'].items() if o['mol_meta'][k]['key'] in keys};out['mol_meta']={k:o['mol_meta'][k] for k in out['mols']};return out

def cos(x,y):
 den=np.linalg.norm(x)*np.linalg.norm(y);return float(np.dot(x,y)/den) if den>1e-14 else np.nan

def metrics(scores,targets,target):
 a=np.array(scores,float);finite=np.isfinite(a);r=np.full(len(a),np.nan);inv=r.copy()
 if finite.any():r[finite]=rankdata(-a[finite],method='average');inv[finite]=rankdata(a[finite],method='average')
 ix=targets.index(target) if target in targets else None;bad=[i for i,t in enumerate(targets) if t!=target and finite[i]];best=max(bad,key=lambda i:a[i]) if bad else None
 truth=a[ix] if ix is not None else np.nan;rank=r[ix] if ix is not None else np.nan
 return dict(positive_available=ix is not None,same_similarity=truth,correct_rank=rank,MRR=1/rank if np.isfinite(rank) else 0.,Top1=int(rank<=1),Top5=int(rank<=5),Top10=int(rank<=10),best_incorrect=targets[best] if best is not None else None,best_incorrect_similarity=a[best] if best is not None else np.nan,score_margin=truth-a[best] if best is not None else np.nan,candidate_count=len(targets),scorable_candidates=int(finite.sum())),r,inv

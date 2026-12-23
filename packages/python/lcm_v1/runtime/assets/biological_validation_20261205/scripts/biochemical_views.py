"""Fixed quantitative estimands; no retrieval labels or model fitting."""
import numpy as np
STRUCT={'PC','PE','PS','PI','PG','PA','CL','SM','Cer','HexCer','Hex2Cer'}
def cls(k):return k.split(' ')[0].replace('O-','').replace('P-','')
def effect(z,o):
 z=np.asarray(z);n=o['nq'];q=np.log2(z[:n]);c=np.log2(z[n:])
 if 'batch_q' in o:
  effects=[]
  for batch in [1,2]:
   qi=np.asarray(o['batch_q'])==batch;ci=np.asarray(o['batch_c'])==batch
   if not qi.any() or not ci.any():return float('nan')
   effects.append(q[qi].mean()-c[ci].mean())
  return float(np.mean(effects))
 return float(q.mean()-c.mean())
def good(v):return np.all(np.isfinite(v)) and np.all(np.asarray(v)>0)
def pool_ok(o):return not o.get('summary_only') and o.get('quantification') in ['molar_quantity','molar_composition']
def parents(o,keys=None):return {k:np.asarray(v) for k,v in o.get('parents',{}).items() if (keys is None or k in keys) and good(v)}
def views(o,keys=None):
 if o.get('summary_only'):return {'A':{k:float(v) for k,v in o.get('summary',{}).items() if np.isfinite(v) and (keys is None or k in keys)}}
 z=parents(o,keys);ans={'A':{k:effect(v,o) for k,v in z.items()}}
 if not pool_ok(o) or not z:return ans
 total=np.sum(list(z.values()),axis=0);ans['B']={k:effect(v/total,o) for k,v in z.items()}
 st={k:v for k,v in z.items() if cls(k) in STRUCT}
 if st:
  den=np.sum(list(st.values()),axis=0);ans['C']={k:effect(v/den,o) for k,v in st.items()}
 d={}
 for c in sorted({cls(k) for k in z}):
  cs={k:v for k,v in z.items() if cls(k)==c}
  if len(cs)>=2:
   den=np.sum(list(cs.values()),axis=0);d.update({k:effect(v/den,o) for k,v in cs.items()})
 ans['D']=d;return ans
# Native cached S1 keys may have source-specific exclusions. Four views intentionally
# require the same finite parent keys on both sides, never zero-filled measurements.

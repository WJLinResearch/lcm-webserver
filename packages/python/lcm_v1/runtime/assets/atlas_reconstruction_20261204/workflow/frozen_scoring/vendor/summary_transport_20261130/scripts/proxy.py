from common import *
PIDS=CFG['summary_ids']

def eligible_single(k):
 p=properties(k)
 return p['class'] in CFG['single_acyl_carriers'] and p['linkage']=='' and p['oxygen']==0 and np.isfinite(p['carbon']) and p['carbon']>0

def extract_proxy(o):
 s=extract(o).get('S1');out={}
 if s is None:return out
 e=dict(zip(s['keys'],s['e']));classes={};singles={}
 for k,v in e.items():
  p=properties(k);classes.setdefault(p['class'],[]).append(v)
  if eligible_single(k):singles[(p['class'],int(p['carbon']),int(p['db']))]=v
 def put(fid,d):
  if d:out[fid]=vector(sorted(d),[d[k] for k in sorted(d)],n=len(s['keys']))
 for typ,fun in [('mean',np.mean),('median',np.median)]:
  cl={c:fun(v) for c,v in classes.items() if len(v)>=CFG['class_minimum_species']};put('P_C'+typ,cl)
  put('P_Cratio'+('_median' if typ=='median' else ''),{p+'/'+q:cl[p]-cl[q] for p,q in QCFG['class_ratios'] if p in cl and q in cl})
  ac={}
  for (cl,c,d),v in singles.items():ac.setdefault((c,d),[]).append(v)
  ac={a:fun(v) for a,v in ac.items()};lab=lambda a:f'{a[0]}:{a[1]}'
  put('P_F'+typ,{lab(a):v for a,v in ac.items()})
  for fid,dc,dd in [('P_F2',2,0),('P_F3',0,1)]:put(fid+('_median' if typ=='median' else ''),{lab((c+dc,d+dd))+'/'+lab((c,d)):ac[(c+dc,d+dd)]-v for (c,d),v in ac.items() if (c+dc,d+dd) in ac})
 put('P_A1',{f'{cl}|{c}:{d}':v for (cl,c,d),v in singles.items()})
 for fid,dc,dd in [('P_A2',2,0),('P_A3',0,1)]:put(fid,{f'{cl}|{c+dc}:{d+dd}/{c}:{d}':singles[(cl,c+dc,d+dd)]-v for (cl,c,d),v in singles.items() if (cl,c+dc,d+dd) in singles})
 put('P_D2',{f'{p}/{q}|{c}:{d}':v-singles[(q,c,d)] for (cl,c,d),v in singles.items() for p,q in CFG['single_acyl_cross_carrier_pairs'] if p==cl and (q,c,d) in singles})
 return out

def score(a,b,fid):
 if a is None or b is None:return np.nan,[], 'missing_supported_features'
 keys=sorted(set(a['keys'])&set(b['keys']))
 if len(keys)<CFG['minimum_features'][fid]:return np.nan,keys,'insufficient_shared_features'
 aa=dict(zip(a['keys'],a['e']));bb=dict(zip(b['keys'],b['e']));s=cos([aa[k] for k in keys],[bb[k] for k in keys]);return s,keys,'eligible_summary_proxy' if np.isfinite(s) else 'zero_response_norm'

def subset_vector(v,keys):
 if v is None:return None
 d=dict(zip(v['keys'],v['e']));kk=sorted(set(keys)&set(d));return vector(kk,[d[k] for k in kk],n=v['n_measurements']) if kk else None

def single_only(o):
 if o.get('summary_only'):return None
 out=fixed_panel(o,[k for k in o['parents'] if eligible_single(k)]);out['mols']={};out['mol_meta']={}
 for k,v in out['parents'].items():
  p=properties(k);m=f'{p["class"]}|{p["carbon"]}:{p["db"]}';out['mols'][m]=v;out['mol_meta'][m]=dict(cls=p['class'],key=k,acyl=[(p['carbon'],p['db'])])
 return out

def quantitative_single_cross(o):
 if o.get('summary_only'):return None
 raw={}
 for k,v in o['parents'].items():
  if eligible_single(k):
   p=properties(k);raw[(p['class'],p['carbon'],p['db'])]=v
 values={f'{p}/{q}|{c}:{d}':np.log2(v/raw[(q,c,d)]) for (cl,c,d),v in raw.items() for p,q in CFG['single_acyl_cross_carrier_pairs'] if cl==p and (q,c,d) in raw}
 if not values:return None
 keys=sorted(values);z=np.column_stack([values[k] for k in keys]);e,se=estimate(z,o);return vector(keys,e,se,z,len(raw))

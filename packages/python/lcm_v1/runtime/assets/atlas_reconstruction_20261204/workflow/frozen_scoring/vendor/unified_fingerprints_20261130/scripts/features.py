from pathlib import Path
import sys,json,itertools
from collections import Counter
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'scripts'))
from profiles import estimate,restricted
from core import properties
CFG=json.loads((ROOT/'config/protocol.json').read_text())
IDS=list(CFG['minimum_features'])

def vector(keys,e,se=None,z=None,n=0):return dict(keys=list(keys),e=np.asarray(e,float),se=np.full(len(keys),np.nan) if se is None else np.asarray(se,float),z=z,n_measurements=n)

def species_edges(keys,kind):
 out=[];p={k:properties(k) for k in keys};lookup={(a['class'],a['linkage'],a['oxygen'],a['carbon'],a['db']):k for k,a in p.items()}
 for s,a in p.items():
  if not np.isfinite(a['carbon']):continue
  dest=[]
  if kind=='S3':
   for numerator,denominator in CFG['class_ratios']:
    if denominator==a['class']:dest.append((numerator,a['linkage'],a['oxygen'],a['carbon'],a['db']))
  elif kind=='S4':dest=[(a['class'],a['linkage'],a['oxygen'],a['carbon']+2,a['db'])]
  elif kind=='S5':dest=[(a['class'],a['linkage'],a['oxygen'],a['carbon'],a['db']+1)]
  for d in dest:
   numerator=lookup.get(d)
   if numerator:out.append((numerator,s))
 return sorted(set(out))

def extract(o,grid=None):
 out={};is_summary=o.get('summary_only',False)
 def put(fid,values):
  if not values:return
  keys=sorted(values);z=np.column_stack([values[k] for k in keys]);e,se=estimate(z,o);out[fid]=vector(keys,e,se,z,len(o['mols']) if fid[0] in 'FAD' or fid=='S2' else len(o['parents']))
 if is_summary:out['S1']=vector(sorted(o['summary']),[o['summary'][k] for k in sorted(o['summary'])],n=len(o['summary']))
 else:put('S1',{k:np.log2(v) for k,v in o['parents'].items()});put('S2',{k:np.log2(v) for k,v in o['mols'].items()})
 if 'S1' in out:
  s=out['S1'];pos={k:i for i,k in enumerate(s['keys'])}
  for fid in ['S3','S4','S5']:
   edges=species_edges(s['keys'],fid);keys=[p+' ~ '+q for p,q in edges]
   if edges:
    ii=[pos[p] for p,q in edges];jj=[pos[q] for p,q in edges]
    if s['z'] is not None:
     z=s['z'][:,ii]-s['z'][:,jj];e,se=estimate(z,o)
    else:z=None;e=s['e'][ii]-s['e'][jj];se=None
    out[fid]=vector(keys,e,se,z,s['n_measurements'])
  classes={}
  for i,k in enumerate(s['keys']):classes.setdefault(properties(k)['class'],[]).append(i)
  valid=[i for ix in classes.values() if len(ix)>=2 for i in ix]
  if valid:
   e=s['e'].copy();z=s['z'].copy() if s['z'] is not None else None
   for ix in classes.values():
    if len(ix)<2:continue
    e[ix]-=e[ix].mean()
    if z is not None:z[:,ix]-=z[:,ix].mean(axis=1,keepdims=True)
   se=estimate(z[:,valid],o)[1] if z is not None else None;out['S6']=vector([s['keys'][i] for i in valid],e[valid],se,z[:,valid] if z is not None else None,s['n_measurements'])
  out['T3']=s
  edges=[];vals=[];ses=[];zs=[]
  for f in ['S4','S5']:
   if f in out:edges+=out[f]['keys'];vals.extend(out[f]['e']);ses.extend(out[f]['se']);zs.append(out[f]['z'])
  if edges:out['T4']=vector(edges,vals,ses,np.column_stack(zs) if all(z is not None for z in zs) else None,s['n_measurements'])
  # Bins retain only measured, compatible structural strata.
  bins={}
  for i,k in enumerate(s['keys']):
   a=properties(k)
   if np.isfinite(a['carbon']):bins.setdefault(f"{a['class']}|{a['linkage']}|{a['oxygen']}|{a['carbon']//4}|{a['db']//2}",[]).append(i)
  if bins:out['T1']=vector(sorted(bins),[s['e'][bins[k]].mean() for k in sorted(bins)],n=s['n_measurements'])
  if grid:
   p=[properties(k) for k in s['keys']];a=np.array([[x['carbon'],x['db']] for x in p]);st=[(x['class'],x['linkage'],x['oxygen']) for x in p];rows=[];labels=[]
   for key,ss,c,db in grid:
    dist=np.abs(a[:,0]-c)/2+np.abs(a[:,1]-db);w=np.where(np.array([x==ss for x in st])&(dist<=2),np.exp(-dist),0);w=np.nan_to_num(w)
    if w.sum()>0:rows.append(w@s['e']/w.sum());labels.append(key)
   if rows:out['T2']=vector(labels,rows,n=s['n_measurements'])
 if is_summary:return out
 classes={}
 for k,v in o['parents'].items():classes.setdefault(properties(k)['class'],[]).append(v)
 cq={c:np.sum(v,axis=0) for c,v in classes.items() if len(v)>=CFG['class_minimum_species']}
 put('C1',{c:np.log2(v) for c,v in cq.items()})
 put('C2',{p+'/'+s:np.log2(cq[p]/cq[s]) for p,s in CFG['class_ratios'] if p in cq and s in cq})
 if cq:
  total=np.sum(list(cq.values()),axis=0);put('C3',{c:np.log2(v/total) for c,v in cq.items()})
 acyl={};car={}
 for k,v in o['mols'].items():
  a=o['mol_meta'][k]
  for chain,count in Counter(a['acyl']).items():
   acyl[chain]=acyl.get(chain,0)+count*v;cc=(a['cls'],chain);car[cc]=car.get(cc,0)+count*v
 label=lambda a:f'{a[0]}:{a[1]}'
 put('F1',{label(a):np.log2(v) for a,v in acyl.items()})
 for fid,dc,dd in [('F2',2,0),('F3',0,1)]:put(fid,{label((c+dc,d+dd))+'/'+label((c,d)):np.log2(acyl[(c+dc,d+dd)]/v) for (c,d),v in acyl.items() if (c+dc,d+dd) in acyl})
 if acyl:
  total=np.sum(list(acyl.values()),axis=0)
  for fid,grp in [('F4',lambda a:'SFA' if a[1]==0 else 'MUFA' if a[1]==1 else 'PUFA'),('F5',lambda a:'C'+str(a[0])),('F6',lambda a:'DB'+str(a[1]))]:
   dd={}
   for a,v in acyl.items():g=grp(a);dd[g]=dd.get(g,0)+v
   put(fid,{g:np.log2(v/total) for g,v in dd.items()})
 put('A1',{c+'|'+label(a):np.log2(v) for (c,a),v in car.items()})
 for fid,dc,dd in [('A2',2,0),('A3',0,1)]:put(fid,{c+'|'+label((a[0]+dc,a[1]+dd))+'/'+label(a):np.log2(car[(c,(a[0]+dc,a[1]+dd))]/v) for (c,a),v in car.items() if (c,(a[0]+dc,a[1]+dd)) in car})
 if car:
  cq={c:{a:v for (cc,a),v in car.items() if cc==c} for c in sorted({c for c,a in car})};a4={};a5={};a6={}
  for c,pool in cq.items():
   total=np.sum(list(pool.values()),axis=0);logmean=np.mean([np.log2(v) for v in pool.values()],axis=0)
   if len(pool)>=2:a4.update({c+'|'+label(a):np.log2(v)-logmean for a,v in pool.items()})
   for dest,group in [(a5,lambda a:'C'+str(a[0])),(a6,lambda a:'SFA' if a[1]==0 else 'MUFA' if a[1]==1 else 'PUFA')]:
    dd={}
    for a,v in pool.items():g=group(a);dd[g]=dd.get(g,0)+v
    dest.update({c+'|'+g:np.log2(v/total) for g,v in dd.items()})
  put('A4',a4);put('A5',a5);put('A6',a6)
  d1={};d2={};d3={}
  for ac,total in acyl.items():
   carriers={c:v for (c,a),v in car.items() if a==ac}
   if len(carriers)>=2:d1.update({c+'|'+label(ac):np.log2(v/total) for c,v in carriers.items()})
   for p,s in CFG['cross_carrier_pairs']:
    if p in carriers and s in carriers:d2[p+'/'+s+'|'+label(ac)]=np.log2(carriers[p]/carriers[s])
   membrane=[v for c,v in carriers.items() if c in CFG['membrane_carriers']]
   if 'TG' in carriers and membrane:d3['TG/membrane|'+label(ac)]=np.log2(carriers['TG']/np.sum(membrane,axis=0))
  put('D1',d1);put('D2',d2);put('D3',d3)
 return out

def structural_grid(profiles):
 d={}
 for o in profiles:
  for k in o.get('summary',o['parents']):
   a=properties(k)
   if np.isfinite(a['carbon']):key=f"{a['class']}|{a['linkage']}|{a['oxygen']}|{a['carbon']}|{a['db']}";d[key]=(key,(a['class'],a['linkage'],a['oxygen']),a['carbon'],a['db'])
 return list(d.values())

def compare(a,b,fid,sim='cosine'):
 if a is None or b is None:return np.nan,[],[],[],'missing_required_measurement'
 if fid in ['T3','T4']:return kernel_compare(a,b,fid)
 keys=sorted(set(a['keys'])&set(b['keys']));n=CFG['minimum_features'][fid]
 if len(keys)<n:return np.nan,keys,[],[],'insufficient_shared_features'
 ip={k:i for i,k in enumerate(a['keys'])};jp={k:i for i,k in enumerate(b['keys'])};x=a['e'][[ip[k] for k in keys]];y=b['e'][[jp[k] for k in keys]];w=np.ones(len(keys))
 if fid[0] in ['A','D']:
  families=[k.split('|')[0] for k in keys];ct=Counter(families);w=np.array([1/ct[f] for f in families])
 if sim=='Pearson':x=x-x.mean();y=y-y.mean()
 elif sim=='Spearman':
  from scipy.stats import rankdata
  x=rankdata(x);y=rankdata(y);x-=x.mean();y-=y.mean()
 den=np.sqrt(np.sum(w*x*x)*np.sum(w*y*y));s=np.sum(w*x*y)/den if den>1e-14 else np.nan
 return s,keys,(w*x*y/den).tolist() if den>1e-14 else [],(x-y).tolist(),'eligible' if np.isfinite(s) else 'zero_response_variance'

def kernel_compare(a,b,fid):
 def node(k):
  p=properties(k);return (p['class'],p['linkage'],p['oxygen']),p['carbon'],p['db']
 def desc(k):
  if fid=='T3':return [node(k)]
  return [node(x) for x in k.split(' ~ ')]
 qa=[desc(k) for k in a['keys']];rb=[desc(k) for k in b['keys']]
 def kernel(ds,es,ks,ls):
  out=np.ones((len(ds),len(es)))
  for h in range(1 if fid=='T3' else 2):
   dc=np.abs(np.array([d[h][1] for d in ds])[:,None]-np.array([e[h][1] for e in es])[None,:]);dd=np.abs(np.array([d[h][2] for d in ds])[:,None]-np.array([e[h][2] for e in es])[None,:]);co=np.array([[d[h][0]==e[h][0] for e in es] for d in ds]);out*=np.nan_to_num(co*np.exp(-dc/2-dd))
  if fid=='T4':
   # Preserve ratio orientation and signed increments, not merely endpoint classes.
   delta=lambda d:(d[0][1]-d[1][1],d[0][2]-d[1][2]);out*=np.array([[delta(d)==delta(e) for e in es] for d in ds])
  exact=np.array(ks)[:,None]==np.array(ls)[None,:]
  return .5*exact+.5*out
 cross=kernel(qa,rb,a['keys'],b['keys']);ia=np.flatnonzero(cross.max(axis=1)>=.5*np.exp(-4));ib=np.flatnonzero(cross.max(axis=0)>=.5*np.exp(-4));minimum=CFG['minimum_features'][fid]
 if len(ia)<minimum or len(ib)<minimum:return np.nan,[],[],[],'insufficient_structural_support'
 qa=[qa[i] for i in ia];rb=[rb[i] for i in ib];ka=[a['keys'][i] for i in ia];kb=[b['keys'][i] for i in ib];x=a['e'][ia];y=b['e'][ib];g=kernel(qa,rb,ka,kb);xx=kernel(qa,qa,ka,ka);yy=kernel(rb,rb,kb,kb)
 if y.ndim==1:y=y[:,None]
 den=np.sqrt(max(0,x@xx@x)*np.maximum(0,np.sum(y*(yy@y),axis=0)));scores=np.divide(x@g@y,den,out=np.full(y.shape[1],np.nan),where=den>1e-14);contrib=np.divide(x[:,None]*(g@y),den[None,:],out=np.zeros((len(x),y.shape[1])),where=den[None,:]>1e-14)
 return scores,ka,contrib,kb, 'eligible' if np.isfinite(scores).any() else 'zero_response_variance'

"""Fixed response-before-aggregation fingerprints; never sums effect sizes."""
from collections import defaultdict,Counter
from functools import lru_cache
import json
from pathlib import Path
import numpy as np

VERSION='LCM-response-median-1'
CLASS_ID='C2|response'
_ann_path=Path(__file__).with_name('response_annotations.json')
ANNOTATIONS=json.loads(_ann_path.read_text()) if _ann_path.exists() else {}
UNITS_CACHE={}
def clear_cache():UNITS_CACHE.clear()

@lru_cache(maxsize=30000)
def fallback_annotation(key):
 from .runtime.canonical_annotations import parse_lipid_name,legacy_projection
 return legacy_projection(parse_lipid_name(key.replace('|',' ',1)))

def annotation(o,key):
 return o.get('mol_meta',{}).get(key) or o.get('summary_annotations',{}).get(key) or ANNOTATIONS.get(key) or fallback_annotation(key)

def weighted_median(values,weights):
 x=np.asarray(values,float);w=np.asarray(weights,float);good=np.isfinite(x)&np.isfinite(w)&(w>0);x=x[good];w=w[good]
 if not len(x):return np.nan
 ux,ix=np.unique(x,return_inverse=True);uw=np.bincount(ix,weights=w);cw=uw.cumsum();half=cw[-1]/2;i=int(np.searchsorted(cw,half,side='left'))
 return float((ux[i]+ux[i+1])/2) if i+1<len(ux) and np.isclose(cw[i],half,rtol=1e-12,atol=1e-14) else float(ux[i])

def lipid_units(o,pc):
 """Direct parent wins; otherwise unique molecular children win over derived parent."""
 if id(o) in UNITS_CACHE and UNITS_CACHE[id(o)][0] is o:return UNITS_CACHE[id(o)][1]
 summary=bool(o.get('summary_only'));logged=bool(o.get('log_values') or o.get('molecular_log_values'))
 parents=o.get('summary',{}) if summary else o.get('log_values',{}) if logged else o.get('parents',{})
 mols=o.get('summary_molecular',{}) if summary else o.get('molecular_log_values',{}) if logged else o.get('mols',{})
 children=defaultdict(list);anns={}
 for k in mols:
  a=annotation(o,k)
  if a and a.get('key'):children[a['key']].append(k);anns[k]=a
 units=[]
 for parent in sorted(set(parents)|set(children)):
  direct=o.get('_parent_provenance',{}).get(parent,{}).get('kind')=='direct'
  # Summary parent+children has no reconstruction authority: prefer the coarser
  # explicitly supplied parent and do not count overlapping children.
  if parent in parents and (direct or summary or not children[parent]):
   a=annotation(o,parent);items=[(parent,parents[parent],a)]
  else:items=[(k,mols[k],anns[k]) for k in sorted(children[parent])]
  for key,value,a in items:
   if not a:continue
   x=np.asarray(value,float)
   if summary:
    if x.ndim!=0 or not np.isfinite(x):continue
    if o.get('unit') not in (None,'','log2FC'):continue
    units.append(dict(key=key,annotation=a,effect=float(x),z=None));continue
   if x.ndim!=1 or len(x)!=o.get('nq',0)+o.get('nc',0):continue
   z=x if logged else np.log2(np.where(x>0,x,np.nan))
   effect=pc.estimate(z[:,None],o)[0][0]
   if np.isfinite(effect):units.append(dict(key=key,annotation=a,effect=float(effect),z=z))
 UNITS_CACHE[id(o)]=(o,units)
 return units

def memberships(units,base,pc):
 groups=defaultdict(list)
 for i,u in enumerate(units):
  a=u['annotation'];cls=a['cls']
  if base=='C2':groups[cls].append((i,1.));continue
  level,scope,group=base.split('-')
  if level=='sum':
   feature=pc.chain.sum_feature(a['key'],scope,group)
   if feature is not None:groups[feature].append((i,1.))
   continue
  # Match the existing Individual *acyl* registry. LCB/alkyl/modified chains
  # remain explicit metadata and are not silently recast as fatty-acyl chains.
  if not a.get('acyl_complete'):continue
  ca=a.get('canonical_annotation',{})
  roles=[c for c in ca.get('chain_roles',[]) if c['role'] in ('acyl','N_acyl','O_acyl') and c.get('bond_type')=='ESTER' and not c.get('modifiers')]
  if not roles:continue
  cats=[]
  for c in roles:
   value=f"{c['carbon']}:{c['double_bonds']}" if group=='composition' else f"C{c['carbon']}" if group=='length' else f"Double Bond Number {c['double_bonds']}"
   cats.append((cls+'|' if scope=='class' else '')+c['role']+' · '+value)
  for k,n in Counter(cats).items():groups[k].append((i,n/len(cats)))
 return dict(groups)

def aggregate(effects,groups,min_contributors):
 result={};diagnostics={}
 for key,items in groups.items():
  valid=[(i,w) for i,w in items if np.isfinite(effects[i])]
  if len(valid)<min_contributors:continue
  x=np.array([effects[i] for i,w in valid]);w=np.array([w for i,w in valid]);v=weighted_median(x,w)
  result[key]=v;diagnostics[key]=dict(mean=float(np.average(x,weights=w)),direction_agreement=float(max(w[x>0].sum(),w[x<0].sum())/w.sum()),effective_lipids=len(valid),contribution_weight=float(w.sum()))
 return result,diagnostics

def build_view(o,base,pc):
 units=lipid_units(o,pc)
 if not units:return None
 groups=memberships(units,base,pc);minimum=2 if base=='C2' else 1
 values,diagnostics=aggregate(np.array([u['effect'] for u in units]),groups,minimum)
 if not values:return None
 keys=sorted(values);z=np.column_stack([u['z'] for u in units]) if all(u['z'] is not None for u in units) else None
 return dict(keys=keys,e=np.array([values[k] for k in keys]),z=None,se=None,_minimum_features=pc.MIN[base],response_z=z,response_groups=groups,response_min_contributors=minimum,response_lipid_ids=[u['key'] for u in units],diagnostics=diagnostics,estimand='Median response of observed eligible lipid features; not pooled amount or free-fatty-acid concentration')

def strength(o,v,seed,pc):
 empty=(np.nan,np.nan,np.nan,'insufficient sample-level lipid responses/controls')
 if not v or v.get('response_z') is None or o.get('summary_only') or not isinstance(o.get('nq'),int) or min(o['nq'],o['nc'])<2:return empty
 rms=float(np.sqrt(np.mean(np.asarray(v['e'])**2)))
 if o.get('paired'):return rms,np.nan,np.nan,'paired sham unavailable'
 cc=np.asarray(v['response_z'])[o['nq']:];rng=np.random.default_rng(20261203+seed);null=[]
 for _ in range(256):
  if 'batch_q' in o:
   ds=[]
   for batch in sorted(set(o['batch_q'])):
    c=cc[np.asarray(o['batch_c'])==batch];nq=sum(x==batch for x in o['batch_q']);sampled=np.concatenate([c[rng.integers(len(c),size=nq)],c[rng.integers(len(c),size=len(c))]])
    boot=dict(o,nq=nq,nc=len(c),paired=False);boot.pop('batch_q',None);boot.pop('batch_c',None);ds.append(pc.estimate(sampled,boot)[0])
   ef=np.asarray(ds).mean(0)
  else:
   sampled=np.concatenate([cc[rng.integers(len(cc),size=o['nq'])],cc[rng.integers(len(cc),size=len(cc))]])
   boot=dict(o,nc=len(cc),paired=False);ef=pc.estimate(sampled,boot)[0]
  values,_=aggregate(ef,v['response_groups'],v['response_min_contributors']);x=np.array(list(values.values()))
  null.append(float(np.sqrt(np.mean(x*x))) if len(x)>=v['_minimum_features'] else np.nan)
 if not np.isfinite(null).all():return rms,np.nan,np.nan,'256 lipid-response draws; at least one draw lacked required category contributors/features'
 return rms,float(np.quantile(null,.9)),float(np.quantile(null,.95)),'256 whole-control-vector draws; lipid response rebuilt then median aggregated; dependent diagnostic'


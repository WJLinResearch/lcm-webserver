"""Only approved numeric definitions; never import historical workflow entry points."""
from base import *
import ast,importlib.util,types,re,itertools,collections,warnings
import numpy as np,pandas as pd
from collections import Counter
ASSETS=BASE/'LCM-next-stage-20261212/provenance/scoring_source_snapshot/python_assets'
VENDOR=ASSETS/'atlas_reconstruction_20261204/workflow/frozen_scoring/vendor'

def functions(path,names,ns):
 tree=ast.parse(Path(path).read_text());nodes=[n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in names]
 assert {n.name for n in nodes}==set(names),(path,names)
 exec(compile(ast.Module(body=nodes,type_ignores=[]),str(path),'exec'),ns)

warnings.filterwarnings('ignore',category=RuntimeWarning)
ns=dict(np=np,pd=pd,re=re,hashlib=hashlib,Counter=Counter,CLASSES={'PC','PE','PS','PI','PG','PA','LPC','LPE','LPS','LPI','LPG','LPA','DG','TG','CE','Cer','SM','HexCer','Hex2Cer'})
functions(VENDOR/'scripts/core.py',['canonical','properties'],ns)
ns['GLYC']={'PC':2,'PE':2,'PS':2,'PI':2,'PG':2,'PA':2,'DG':2,'TG':3,'LPC':1,'LPE':1,'LPS':1,'LPI':1,'LPG':1,'LPA':1,'CE':1}
functions(VENDOR/'reaction_fingerprint_20261130/multilevel/scripts/analyze.py',['annotate'],ns)
functions(VENDOR/'unified_fingerprints_20261130/scripts/profiles.py',['estimate'],ns)
ns['CFG']=readj(VENDOR/'unified_fingerprints_20261130/config/protocol.json')
functions(VENDOR/'unified_fingerprints_20261130/scripts/features.py',['vector','species_edges','extract'],ns)
functions(BASE/'LCM-next-stage-20261212/scripts/phase1_cache_qc.py',['subs','halves','directional','strength'],ns)
annotate=ns['annotate'];properties=ns['properties'];estimate=ns['estimate'];halves=ns['halves'];strength=ns['strength'];directional=ns['directional']
spec=importlib.util.spec_from_file_location('frozen_profile_io',ASSETS/'atlas_reconstruction_20261204/workflow/frozen_scoring/profile_io.py');pio=importlib.util.module_from_spec(spec);spec.loader.exec_module(pio)
# Only grouped measurement extraction is called; compare/attach functions are never called.
spec=importlib.util.spec_from_file_location('frozen_chain',ASSETS/'deployment/chain_composition.py');chain=importlib.util.module_from_spec(spec);spec.loader.exec_module(chain)
sys=__import__('sys')
def pooling_legal(o):return not o.get('summary_only') and (o.get('quantification') in ['molar_quantity','molar_composition','species_specific_normalization:verified_class_molar_fraction'] or o.get('_verified_semquant_pooling',False))
def percentage_legal(o):return not o.get('summary_only') and (o.get('quantification') in ['molar_quantity','molar_composition'] or o.get('_verified_semquant_percentage',False))
sys.modules['cb_common']=types.SimpleNamespace(lcm=types.SimpleNamespace(properties=properties,pool_ok=pooling_legal))

NATIVE_CACHE={}
def native(o):
 if id(o) in NATIVE_CACHE and NATIVE_CACHE[id(o)][0] is o:return NATIVE_CACHE[id(o)][1]
 out=_native(o);NATIVE_CACHE[id(o)]=(o,out);return out

def _native(o):
 # Published log2 intensity is already transformed. No second logarithm.
 if o.get('log_values'):
  out={}
  for b,k in [('S1','log_values'),('S2','molecular_log_values')]:
   dd=o.get(k,{})
   if dd:
    keys=sorted(dd);z=np.column_stack([dd[k] for k in keys]);e,se=estimate(z,o);out[b]=dict(keys=keys,z=z,e=e,se=se)
  return {k:filtered for k,v in out.items() if (filtered:=filter_vector(v))}
 # Only the four approved native levels are constructed. Linear quantities are
 # pooled before logarithms; published effect summaries are never pooled.
 out={}
 if o.get('summary_only'):
  kk=sorted(o.get('summary',{}));out['S1']=dict(keys=kk,e=np.asarray([o['summary'][k] for k in kk]),z=None)
 else:
  for base,field in [('S1','parents'),('S2','mols')]:
   dd=o.get(field,{})
   if dd:
    kk=sorted(dd);z=np.log2(np.column_stack([dd[k] for k in kk]));e,se=estimate(z,o);out[base]=dict(keys=kk,z=z,e=e,se=se)
  pools={};members={}
  for k,v in o.get('parents',{}).items():
   cls=properties(k)['class'];pools.setdefault(cls,[]).append(v);members.setdefault(cls,[]).append(k)
  dd={c:observed_sum(v,axis=0) for c,v in pools.items() if len(v)>=ns['CFG']['class_minimum_species']}
  audit={c:member_coverage(pools[c],o,members[c]) for c in dd}
  dd.update(o.get('class_quantities',{}))
  for c in o.get('class_quantities',{}):
   audit[c]=o.get('_lower_resolution_provenance',{}).get(c,{}).get('member_coverage',member_coverage([dd[c]],o,[c]))
  if dd:
   kk=sorted(dd);z=np.log2(np.column_stack([dd[k] for k in kk]));e,se=estimate(z,o);out['C1']=dict(keys=kk,z=z,e=e,se=se,member_coverage=audit)
  acyl={};members={}
  for k,v in o.get('mols',{}).items():
   a=o['mol_meta'][k]
   for chain,count in Counter(a['acyl']).items():
    key=a['cls']+'|'+str(chain[0])+':'+str(chain[1]);acyl.setdefault(key,[]).append(count*v);members.setdefault(key,[]).append(k)
  dd={k:observed_sum(v,axis=0) for k,v in acyl.items()};audit={k:member_coverage(acyl[k],o,members[k]) for k in dd}
  for (cls,(c,d)),v in o.get('partial_acyl_quantities',{}).items():
   key=cls+'|'+str(c)+':'+str(d)
   if key not in dd:dd[key]=v;audit[key]=member_coverage([v],o,[key])
  if dd:
   kk=sorted(dd);z=np.log2(np.column_stack([dd[k] for k in kk]));e,se=estimate(z,o);out['A1']=dict(keys=kk,z=z,e=e,se=se,member_coverage=audit)
 if o.get('quantification')=='species_specific_normalization:verified_class_molar_fraction':
  # Fractions calibrated within a class do not reveal between-class abundance.
  out.pop('C1',None)
 return {k:filtered for k,v in out.items() if k in ['S1','S2','C1','A1'] and (k in ['S1','S2'] or pooling_legal(o)) and (filtered:=filter_vector(v))}

def clean_profile(o):
 if o.get('_conversion_contract'):
  from lcm_v1.runtime.measurement_contract import clean_measurements
  return clean_measurements(o)
 o=dict(o);drops=[]
 for kind in ['parents','mols']:
  valid={}
  for k,v in o.get(kind,{}).items():
   v=np.asarray(v,float)
   if v.ndim==1 and np.isfinite(v).all() and np.all(v>0):valid[k]=v
   else:drops.append((kind,k,'nonpositive_or_missing; no imputation'))
  o[kind]=valid
 if not pooling_legal(o):
  # Uniform scale rule applies to old caches too: multiple independently scaled
  # molecular channels cannot become a pooled parent simply because an old
  # preparer had already added them. Individual molecular responses remain.
  count=Counter(x.get('key') for x in o.get('mol_meta',{}).values())
  for k,n in count.items():
   if n>1 and k in o['parents']:
    del o['parents'][k];drops.append(('parents',k,'multiple relative-intensity molecular channels; unverified additive pooling removed'))
 if o.get('summary_only') and not o.get('log_values'):
  o['summary']={k:float(v) for k,v in o.get('summary',{}).items() if np.isfinite(v)}
 return o,drops

def keys(o):
 n=native(o);out={b:list(n.get(b,{}).get('keys',[])) for b in ['S1','S2','C1']}
 for b in chain.CONFIGS:
  if o.get('quantification')=='species_specific_normalization:verified_class_molar_fraction' and '-pooled-' in b:
   out[b]=[];continue
  v=chain.build_view(o,n,b);out[b]=sorted(k for k in v.get('amounts',{}) if not re.search(r'\bnan\b|\bNone\b',k))
 return out

def view(o,b,mode):
 v=native(o).get(b)
 if not v or mode=='matched':return None
 if mode=='study':
  if not percentage_legal(o):return None
  if b=='C1' and o.get('class_quantities'):
   extra=o['class_quantities'];values=[v for k,v in o['parents'].items() if properties(k)['class'] not in extra]+list(extra.values())
  else:values=list(o['parents'].values())
  if not values:return None
  full=observed_sum(values,axis=0)
  if np.any(full<=0):return None
  if v.get('z') is None:return None
  z=v['z']-np.log2(full[:,None]);e,se=estimate(z,o);return filter_vector(dict(keys=v['keys'],z=z,e=e,se=se,denominator=full,denominator_coverage=member_coverage(values,o),member_coverage=v.get('member_coverage',{})))
 return v

def biological_qc(o,design_verified,seed=0):
 NATIVE_CACHE.clear();out=[];parts=halves(o) if design_verified else []
 for b in ['S1','S2','C1']:
  for mode in ['abundance','study','matched']:
   v=view(o,b,mode);vals=[];minn=3 if b=='C1' else 15
   # Technical/unknown replicate vectors never become biological evidence.
   if design_verified and mode!='matched':
    for a,c in parts:
     av=view(a,b,mode);cv=view(c,b,mode)
     if not av or not cv:continue
     common=sorted(set(av['keys'])&set(cv['keys']))
     if len(common)<minn:continue
     ai={k:i for i,k in enumerate(av['keys'])};ci={k:i for i,k in enumerate(cv['keys'])};x=av['e'][[ai[k] for k in common]];y=cv['e'][[ci[k] for k in common]]
     den=np.linalg.norm(x)*np.linalg.norm(y);co=float(x@y/den) if den>1e-14 else np.nan;ag,mc=directional(x,y,minn);vals.append([co,ag,mc])
   med=[]
   for k in range(3):
    a=np.array([x[k] for x in vals]);med.append(float(np.nanmedian(a)) if np.isfinite(a).any() else np.nan)
   co,ag,mc=med;rms,p90,p95,why=strength(o,v,seed) if design_verified else (np.nan,np.nan,np.nan,'biological experimental unit/control independence unverified')
   rep=(np.isfinite(co) and co>=.5) or (np.isfinite(ag) and np.isfinite(mc) and ag>=.7 and mc>=.3)
   known=np.isfinite(co) or np.isfinite(ag);fail=known and not rep or np.isfinite(p95) and not rms>p95
   status='QC failed' if fail else 'QC passed' if known and rep and np.isfinite(p95) and rms>p95 else 'QC unknown'
   out.append(dict(base=b,mode=mode,reproducibility_cosine=co,directional_agreement=ag,MCC=mc,signal_RMS=rms,control_P95=p95,QC_status=status,biological_design_verified=design_verified,partitions=len(vals),control_procedure=why))
 return out

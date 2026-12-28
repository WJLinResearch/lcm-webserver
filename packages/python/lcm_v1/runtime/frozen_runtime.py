"""Frozen numeric functions and private artifact helpers; avoid vendor common.py shadowing."""
from pathlib import Path
import os,sys,json,hashlib,ast,pickle,collections,copy,datetime,warnings,re,functools
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parent;OUT=ROOT;PROV=ROOT;CACHE=ROOT
import types
sys.path.insert(0,str(ROOT/'assets'))
from deployment.web import engine
from . import expanded_names,observed_math
from .observed_sum import observed_sum,member_coverage
from .input_policy import parse_uploaded as observed_parse_uploaded,read_csv_input as canonical_read_csv_input
expanded_names.configure(engine.annotate)
engine.annotate=expanded_names.annotate
engine.parse_uploaded=observed_parse_uploaded
engine.read_csv_input=canonical_read_csv_input
old=types.SimpleNamespace(ASSETS=ROOT/'assets',engine=engine)
from deployment import chain_composition as chain
from deployment.composition_modes import weighted_cosine,profile_compositions
from matched import parent_subset
pio=sys.modules['profile_io']
ASSETS=old.ASSETS;VENDOR=ASSETS/'atlas_reconstruction_20261204/workflow/frozen_scoring/vendor'
warnings.filterwarnings('ignore',category=RuntimeWarning)

def read(p):return json.loads(Path(p).read_text())
def clean(v):
 if isinstance(v,dict):return {str(k):clean(x) for k,x in v.items()}
 if isinstance(v,(list,tuple)):return [clean(x) for x in v]
 if isinstance(v,np.ndarray):return clean(v.tolist())
 if isinstance(v,np.generic):return clean(v.item())
 if isinstance(v,float) and not np.isfinite(v):return None
 if isinstance(v,Path):return str(v)
 return v
def write(p,v):Path(p).write_text(json.dumps(clean(v),ensure_ascii=False,indent=2,allow_nan=False)+'\n')
def csv(name,v):pd.DataFrame(v).to_csv(PROV/name,index=False)
def rows(p):return pd.read_csv(p,low_memory=False).fillna('').to_dict('records')
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def truth(v):return str(v).lower() in ['true','1']
def finite(v):
 try:return np.isfinite(float(v))
 except (TypeError,ValueError):return False
def number(v):return float(v) if finite(v) else np.nan
def funcs(path,names,ns):
 tree=ast.parse(Path(path).read_text());nodes=[n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in names];assert {n.name for n in nodes}==set(names)
 exec(compile(ast.Module(body=nodes,type_ignores=[]),str(path),'exec'),ns)

ns=dict(np=np,pd=pd,re=re,hashlib=hashlib,Counter=collections.Counter,CLASSES={'PC','PE','PS','PI','PG','PA','LPC','LPE','LPS','LPI','LPG','LPA','DG','TG','CE','Cer','SM','HexCer','Hex2Cer'})
funcs(VENDOR/'scripts/core.py',['canonical','properties'],ns)
ns['GLYC']={'PC':2,'PE':2,'PS':2,'PI':2,'PG':2,'PA':2,'DG':2,'TG':3,'LPC':1,'LPE':1,'LPS':1,'LPI':1,'LPG':1,'LPA':1,'CE':1}
funcs(VENDOR/'reaction_fingerprint_20261130/multilevel/scripts/analyze.py',['annotate'],ns)
funcs(VENDOR/'unified_fingerprints_20261130/scripts/profiles.py',['estimate'],ns)
ns['CFG']=read(VENDOR/'unified_fingerprints_20261130/config/protocol.json')
funcs(VENDOR/'unified_fingerprints_20261130/scripts/features.py',['vector','species_edges','extract'],ns)
funcs(ROOT/'qc_definitions.py',['subs','halves','directional','strength'],ns)
ns.update(properties=expanded_names.properties,annotate=expanded_names.annotate,
          estimate=observed_math.estimate,strength=observed_math.strength,
          filter_vector=observed_math.filter_vector,observed_math=observed_math,observed_sum=observed_sum,member_coverage=member_coverage)
ns.update(ns=ns,NATIVE_CACHE={},chain=chain,warnings=warnings)
funcs(ROOT/'method_helpers.py',['pooling_legal','percentage_legal','native','_native','clean_profile','keys','view'],ns)
native=ns['native'];view=ns['view'];pooling=ns['pooling_legal'];percentage=ns['percentage_legal'];properties=functools.lru_cache(maxsize=None)(ns['properties']);halves=ns['halves'];strength=ns['strength'];directional=ns['directional'];estimate=ns['estimate']
sys.modules['cb_common'].lcm.properties=expanded_names.properties
BASES=['S1','S2','C1',*chain.CONFIGS,'C2'];MODES=['abundance','study','matched'];CONFIGS=[(b,m) for b in BASES if b!='C2' for m in MODES]+[('C2','response')]+[(b,'response') for b in chain.CONFIGS];CIDS=[b+'|'+m for b,m in CONFIGS];MIN={b:15 if b in ['S1','S2'] else 3 if b in ['C1','C2'] else chain.minimum(b) for b in BASES}
NAMES={'S1':'Lipid species','S2':'Lipid molecular species','C1':'Lipid class abundance','C2':'Lipid class response (median log2FC)'}
for b in chain.CONFIGS:
 a,c,d=b.split('-');NAMES[b]=f"{'Sum composition' if a=='sum' else 'Individual acyl chains'} / {'Pool across classes' if c=='pooled' else 'Compare by class'} / "+dict(composition='Chain composition',length='Chain length',bonds='Double Bond Number')[d]
MODE_NAMES={'abundance':'Amount','study':'Full-panel Percentage (%)','matched':'Shared-panel Percentage (%)','response':'Response (median log2FC)'}
def label(k):
 b,m=CONFIGS[k];return NAMES[b]+' / '+MODE_NAMES[m]
def legal(o,b,m):return b in ['S1','S2'] and m=='abundance' or pooling(o) and (m=='abundance' or percentage(o))
def align(a,b):
 if not a or not b:return [],np.array([]),np.array([])
 ai={k:i for i,k in enumerate(a['keys'])};bi={k:i for i,k in enumerate(b['keys'])};kk=sorted(set(ai)&set(bi));return kk,np.asarray(a['e'])[[ai[k] for k in kk]],np.asarray(b['e'])[[bi[k] for k in kk]]
def cos(a,b,base):
 kk,x,y=align(a,b)
 if len(kk)<MIN[base]:return np.nan,len(kk),'insufficient_features'
 good=np.isfinite(x)&np.isfinite(y)
 if not good.all():kk=[k for k,g in zip(kk,good) if g];x=x[good];y=y[good]
 if len(kk)<MIN[base]:return np.nan,len(kk),'insufficient_finite_features'
 s,why=weighted_cosine(x,y,kk,'A1' if '-class-' in base else 'F1');return np.nan if s is None else s,len(kk),why
def hash_profile(o):return hashlib.sha256(json.dumps(pio.encode(o),sort_keys=True,separators=(',',':')).encode()).hexdigest()
def native_signature(v):
 if not v:return ''
 return hashlib.sha256(json.dumps(list(v['keys'])).encode()+np.asarray(v['e'],dtype='<f8').tobytes()).hexdigest()
def load():return pio.load(OUT/'FROZEN_LCM_REFERENCE.private.json.gz')['records']
def prepare_views(records):
 path=CACHE/'numeric_views.pkl';hashes=[hash_profile(r['profile']) for r in records]
 if path.exists():
  x=pickle.loads(path.read_bytes())
  if x['hashes']==hashes:return x['natives'],x['chains']
 natives=[native(r['profile']) for r in records];chains={b:[chain.build_view(r['profile'],n,b) if legal(r['profile'],b,'abundance') else {'status':'unsupported_numerical_scale'} for r,n in zip(records,natives)] for b in chain.CONFIGS}
 path.write_bytes(pickle.dumps(dict(hashes=hashes,natives=natives,chains=chains),protocol=5));return natives,chains

def qc_numeric(o,index,needed):
 """Exact December12 splits, medians, thresholds and bootstrap seed schedule."""
 out=[];parts=halves(o)
 for b,m in needed:
  vals=[];vv=view(o,b,m)
  for a,c in parts:
   av=view(a,b,m);cv=view(c,b,m);kk,x,y=align(av,cv)
   if len(kk)<MIN[b]:continue
   co,_,_=cos(av,cv,b);ag,mc=directional(x,y,MIN[b]);vals.append([co,ag,mc])
  med=[]
  for col in range(3):
   values=np.array([v[col] for v in vals]);med.append(float(np.nanmedian(values)) if np.isfinite(values).any() else np.nan)
  rms,p90,p95,why=strength(o,vv,1000*index+CONFIGS.index((b,m)))
  out.append(dict(base=b,mode=m,reproducibility_cosine=med[0],directional_agreement=med[1],MCC=med[2],signal_RMS=rms,control_P95=p95,control_procedure=why,partitions=len(vals),seed=1000*index+CONFIGS.index((b,m))))
 return out

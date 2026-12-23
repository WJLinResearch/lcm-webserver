from strength_common import *
from scipy.special import erf
import collections
DX=ROOT/'directional';DR=DX/'results';DD=DX/'data';DC=DX/'config'
# Release adapter: removed import-time output-directory creation; scientific functions unchanged.
METHODS=['D1_sign','D2_t0.10','D2_t0.25','D3_MCC','D4_uncertainty_sign']
FIDS=bc.IDS

def freeze_direction():
 pin();p=DC/'prespecified_directional_protocol.json';spec=dict(base='LCM Preliminary v1.0 79610ea;93knownqueries24targets342developmentprofiles338geneticrefs',methods=METHODS,neutral_thresholds=[.10,.25],neutral_rule='abs(response)<=threshold neutral;exclude if either profile neutral;do not count neutral/neutral agreement',missing='NA remains unavailable;never zero filled',minimum_directional_support='same prespecified per-fingerprint feature count as historical magnitude;applied after neutral exclusion',MCC='binary up/down,undefined denominator returns NA',D4='per-feature sign confidence |2Phi(effect/SE)-1| from original replicate-aware effect uncertainty;pair weight sqrt(rq*rr);unknown SE gets neutral weight1 explicitly unknown;no magnitude weights or label matching',integration='source-balanced profiles;mean fingerprint scores within six existing families then equal mean available families;exclude T3/T4 aliases from fusion;no learnedweights',mixed='fixed .5Speciescosine+.5S1DCS;both required',structural='T1 rebuilt shared parent panel;T2 sign after supported local response smoothing;T3/T4 sign-transformed original structural kernels,not confusion counts;MCC/ternary/uncertainty undefined for kernel score;do not invent MCC across unmatched lipids',estimands='retain existing matched reconstruction eligibility,quantification labels and all scale incompatibility flags;sign not normalization correction',evaluation='all93 and excludingmouseCERS2;query,target,source metrics;paired cluster CI;no threshold selection and no external tuning',external='all previous MBOAT7,CERS6 and new IMPC already inspected:retrospective only;new untouched source required for prospective validation',prior_MCC_method='https://doi.org/10.1093/nar/gky626',seed=20261203)
 if p.exists():assert json.loads(p.read_text())==spec
 else:writejson(p,spec)
 paths=[DC/'prespecified_directional_protocol.json',Path(__file__),PROJECT/'breakthrough_20261202/data/expanded_profiles_v3.pkl',PROJECT/'breakthrough_20261202/results/updated_reference_registry_v3.csv'];freeze=DC/'before_directional_outcomes.json'
 v={str(x.relative_to(PROJECT)):sha(x) for x in paths}
 if not freeze.exists():writejson(freeze,dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),sha256=v,stage='before any directional retrieval outcome'))

def full_native(o):
 out=lcm.extract(o);out.update(lcm.extract_proxy(o));stripped=bc.native(o)
 for fid,b in stripped.items():
  a=out.get(fid)
  if not a or tuple(a['keys'])!=tuple(b['keys']) or not np.allclose(a['e'],b['e'],equal_nan=True):out[fid]=dict(b,se=np.full(len(b['keys']),np.nan),z=None)
 out={f:a for f,a in out.items() if f in stripped}
 if 'T1' in out and 'S1' in out and out['S1'].get('z') is not None:
  s=out['S1'];groups={}
  for h,k in enumerate(s['keys']):
   a=lcm.properties(k)
   if np.isfinite(a['carbon']):groups.setdefault(f"{a['class']}|{a['linkage']}|{a['oxygen']}|{a['carbon']//4}|{a['db']//2}",[]).append(h)
  a=out['T1'];z=np.column_stack([s['z'][:,groups[k]].mean(axis=1) for k in a['keys']]);e,se=estimate(z,o);a.update(z=z,se=se)
 return out

class FullAdapter(Adapter):
 def __init__(self,objects):self.objects=objects;self.natives=[full_native(o) for o in objects]
 @functools.lru_cache(maxsize=512)
 def subset(self,index,kind,keys):
  from matched import parent_subset,mol_subset
  o=self.objects[index];return full_native(parent_subset(o,keys) if kind=='parent' else mol_subset(o,keys))

def confidence(e,se):
 e=np.asarray(e,float);se=np.asarray(se,float);r=np.ones(len(e));known=np.isfinite(se)&(se>=0);nz=known&(se>0);r[nz]=erf(np.abs(e[nz])/(np.sqrt(2)*se[nz]));r[known&(se==0)&(e==0)]=0
 return r,known

def aligned(a,b):
 if not a or not b:return [],np.array([]),np.array([]),np.array([]),np.array([])
 common=sorted(set(a['keys'])&set(b['keys']));ia={k:h for h,k in enumerate(a['keys'])};ib={k:h for h,k in enumerate(b['keys'])};i=[ia[k] for k in common];j=[ib[k] for k in common]
 x=np.asarray(a['e'])[i];y=np.asarray(b['e'])[j];sa=np.asarray(a.get('se',np.full(len(a['keys']),np.nan)))[i];sb=np.asarray(b.get('se',np.full(len(b['keys']),np.nan)))[j];return common,x,y,sa,sb

def directional(x,y,sx=None,sy=None,minimum=15):
 x=np.asarray(x,float);y=np.asarray(y,float);valid=np.isfinite(x)&np.isfinite(y);x=x[valid];y=y[valid];sx=np.full(len(x),np.nan) if sx is None else np.asarray(sx)[valid];sy=np.full(len(y),np.nan) if sy is None else np.asarray(sy)[valid];n=len(x);nz=(x!=0)&(y!=0);a=np.sign(x[nz]);b=np.sign(y[nz]);n0=int(nz.sum());out=np.full(5,np.nan);support=np.zeros(5,dtype=int);support[:]=n0
 for h,tau in [(0,0),(1,.10),(2,.25)]:
  use=(np.abs(x)>tau)&(np.abs(y)>tau);nn=int(use.sum());support[h]=nn
  if nn>=minimum:out[h]=np.mean(np.sign(x[use])*np.sign(y[use]))
 agreement=np.mean(a==b) if n0 else np.nan;pq=np.mean(a>0) if n0 else np.nan;pr=np.mean(b>0) if n0 else np.nan;p0=pq*pr+(1-pq)*(1-pr)
 if n0>=minimum:
  tp=np.sum((a>0)&(b>0));tn=np.sum((a<0)&(b<0));fp=np.sum((a<0)&(b>0));fn=np.sum((a>0)&(b<0));den=np.sqrt(float(tp+fp)*float(tp+fn)*float(tn+fp)*float(tn+fn));out[3]=(tp*tn-fp*fn)/den if den>0 else np.nan
  rq,kq=confidence(x,sx);rr,kr=confidence(y,sy);w=np.sqrt(rq*rr);use=nz&(w>0);support[4]=int(use.sum());out[4]=np.sum(w[use]*np.sign(x[use])*np.sign(y[use]))/w[use].sum() if use.sum()>=minimum else np.nan;known=np.mean(kq[nz]&kr[nz]);unknown=np.mean(~kq[nz]|~kr[nz]);effective=float(w[use].sum()**2/np.sum(w[use]**2)) if use.any() else 0.
 else:known=0.;unknown=1.;effective=0.
 return out,support,dict(shared=n,active=n0,agreement=agreement,query_up_fraction=pq,reference_up_fraction=pr,imbalance_expected_agreement=p0,agreement_beyond_marginals=agreement-p0 if n0 else np.nan,known_pair_uncertainty_fraction=known,unknown_uncertainty_fraction=unknown,weight_concentration_effective_features=effective,MCC_status='defined' if np.isfinite(out[3]) else 'undefined_margin' if n0>=minimum else 'insufficient_support')

def vec_scores(a,b,fid):
 k,x,y,sx,sy=aligned(a,b);sc,n,info=directional(x,y,sx,sy,lcm.MIN[fid]);return sc,n,info,(k,x,y,sx,sy)

def landscape_pair(a,b,qo,ro):
 if not a or not b:return None,None
 sa,ca,da=lcm.nodes(tuple(a['keys']),'T3');sb,cb,db=lcm.nodes(tuple(b['keys']),'T3');ix=[];seen=set()
 for h,k in enumerate(zip(sb[0],cb[0],db[0])):
  if k not in seen:seen.add(k);ix.append(h)
 gs=sb[0][ix];gc=cb[0][ix];gd=db[0][ix];keys=[f'{s}|{c}|{d}' for s,c,d in zip(gs,gc,gd)];outs=[]
 for v,s,c,d,o in [(a,sa[0],ca[0],da[0],qo),(b,sb[0],cb[0],db[0],ro)]:
  dist=np.abs(gc[:,None]-c[None,:])/2+np.abs(gd[:,None]-d[None,:]);w=np.nan_to_num(np.where((gs[:,None]==s[None,:])&(dist<=2),np.exp(-dist),0));sup=w.sum(axis=1);w=np.divide(w,sup[:,None],out=np.zeros_like(w),where=sup[:,None]>0);e=w@v['e'];e[sup==0]=np.nan;se=np.full(len(e),np.nan)
  if v.get('z') is not None:_,se=estimate(v['z']@w.T,o)
  outs.append(dict(keys=keys,e=e,se=se))
 return outs

def family_integrated(mat):
 fam=[]
 for ids in lcm.FAMILIES.values():
  ix=[FIDS.index(f) for f in ids if f not in ['T3','T4']];fam.append(ev.safe_mean(mat[:,ix],axis=1))
 return ev.safe_mean(np.column_stack(fam),axis=1)

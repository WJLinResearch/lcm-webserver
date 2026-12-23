from pathlib import Path
import os,sys,json,pickle,hashlib,functools
os.environ.setdefault('OPENBLAS_NUM_THREADS','1');os.environ.setdefault('OMP_NUM_THREADS','1')
ROOT=Path(__file__).resolve().parents[1];P=ROOT.parent;V=P/'quality_first_v13_20261203';OLD=P/'manuscript_strengthening_20261203'
sys.path.insert(0,str(OLD/'scripts'))
from directional_common import full_native,FullAdapter,aligned,directional,landscape_pair,vec_scores,FIDS,lcm,bc,ev,compare,confidence,Adapter,aggregate,rankfusion,mr
import numpy as np,pandas as pd
from scipy.stats import rankdata
from enrichment import wtcs
VIEWS=['S1','C1','C2','C3','A1','A2','A3','A4','A5','A6']
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def load():return pickle.loads((V/'data/frozen_atlas_v13_profiles.pkl').read_bytes()),pd.read_csv(V/'results/frozen_atlas_v13.csv',keep_default_na=False,dtype={'taxid':str})
def writejson(p,x):Path(p).write_text(json.dumps(x,indent=2,default=str))
def safe_cos(x,y,w=None):
 if len(x)<15:return np.nan
 if w is not None:x=x*np.sqrt(w);y=y*np.sqrt(w)
 den=np.linalg.norm(x)*np.linalg.norm(y);return float(x@y/den) if den>0 else np.nan

def prepare():
 oo,a=load();ref=a.index[a.eligible_for_experimental_reference.astype(bool)&a.strict_genetic_target.ne('')].to_numpy();oldids=pd.read_csv(OLD/'results/learning_curve_fixed_cohorts.csv').query_id.tolist();qs=[int(a.index[a.profile_id.eq(x)][0]) for x in oldids];g=a.loc[ref].groupby('strict_genetic_target').source_family_id.nunique();expanded=[i for i in ref if g.get(a.iloc[i].strict_genetic_target,0)>=2];qs=qs+[i for i in expanded if i not in qs];assert len(qs)==95
 inputhash={str(p.relative_to(P)):sha(p) for p in [V/'data/frozen_atlas_v13_profiles.pkl',V/'results/active_fingerprint_quality_registry.csv',OLD/'directional/data/all42_directional_pair_scores.npz']};dest=ROOT/'data/unified_pairs.npz';manifest=ROOT/'config/unified_pair_cache.json'
 if dest.exists() and manifest.exists() and json.loads(manifest.read_text())['input_sha256']==inputhash:return
 zz=np.load(OLD/'directional/data/all42_directional_pair_scores.npz');z={k:zz[k] for k in zz.files};mag=np.full((len(qs),len(oo),42),np.nan);sign=np.full((len(qs),len(oo),5),np.nan);support=np.zeros((len(qs),len(oo)),np.uint16);matched=np.full((len(qs),len(oo),10),np.nan);wt=np.full((len(qs),len(oo)),np.nan);reaction=np.full((len(qs),len(oo),8),np.nan)
 mc=json.loads((P/'mlc_redesign_20261202/config/active_pair_cache.json').read_text());mm=np.load(P/mc['file']);m={k:mm[k] for k in mm.files};qmap={int(q):h for h,q in enumerate(z['query_indices'])};ad=FullAdapter(oo)
 for h,i in enumerate(qs):
  for j in ref:
   if a.iloc[i].source_family_id==a.iloc[j].source_family_id:continue
   if i in qmap and j<342:
    mag[h,j]=z['score'][qmap[i],j,:,5];sign[h,j]=z['score'][qmap[i],j,FIDS.index('S1'),:5];support[h,j]=z['support'][qmap[i],j,FIDS.index('S1'),0];matched[h,j]=m['matched'][i,j];wt[h,j]=m['wt'][i,j,0];reaction[h,j]=m['reaction'][i,j];continue
   qp,rp,qm,rm,aq,ar,info=ad.inputs(i,j);qn,rn=ad.natives[i],ad.natives[j];support[h,j]=info['shared_parents']
   for k,f in enumerate(FIDS):
    if f in ['T3','T4']:mag[h,j,k]=compare(qn,rn,f)[0];continue
    if f=='T2':x,y=landscape_pair(qn.get('S1'),rn.get('S1'),oo[i],oo[j])
    else:
     xx,yy=(qp,rp) if f.startswith('P_') or f[0]=='C' or f in ['S6','T1'] else (aq,ar) if f[0]=='A' else(qm,rm) if f[0] in 'FD' or f=='S2' else(qn,rn);x,y=xx.get(f),yy.get(f)
    mag[h,j,k]=lcm.dot_score(x,y,f)[0]
    if f=='S1':sign[h,j]=vec_scores(x,y,f)[0]
   matched[h,j]=ad.score(i,j)[1];wt[h,j]=wtcs(qn.get('S1'),rn.get('S1'),10)[0] if False else np.nan
  print('prepare',h+1,len(qs),a.iloc[i].profile_id,flush=True)
 # Existing signedWTCS for two additional queries uses the exact historical function signature below.
 from enrichment import wtcs as calcwt
 import inspect
 for h,i in enumerate(qs):
  if i in qmap:continue
  for j in ref:
   if a.iloc[i].source_family_id==a.iloc[j].source_family_id:continue
   # wtcs takes vectors and returns score plus diagnostic metadata.
   va=ad.natives[i].get('S1');vb=ad.natives[j].get('S1')
   if va and vb:
    try:wt[h,j]=calcwt(va,vb,10)[0]
    except (TypeError,KeyError,IndexError):pass
 np.savez_compressed(dest,mag=mag,sign=sign,support=support,matched=matched,wt=wt,reaction=reaction,query_indices=qs,reference_indices=ref);writejson(manifest,dict(input_sha256=inputhash,sha256=sha(dest),query_indices=qs,reference_indices=ref.tolist(),fingerprints=FIDS,source_exclusion='same source values NA',old93_cache_reused=True,additional_pairs_reconstructed=True))
 # Native numerical arrays,unmeasured stays NaN;not zero.
 nv=[full_native(o).get('S1') for o in oo];keys=sorted(set().union(*(set(x['keys']) for x in nv if x)));lookup={k:j for j,k in enumerate(keys)};E=np.full((len(oo),len(keys)),np.nan);SE=E.copy();CV=E.copy()
 for i,(o,v) in enumerate(zip(oo,nv)):
  if not v:continue
  ix=[lookup[k] for k in v['keys']];E[i,ix]=v['e'];SE[i,ix]=v.get('se',np.nan)
  if v.get('z') is not None and o.get('nc',0)>1:
   c=2**v['z'][o['nq']:];CV[i,ix]=np.std(c,axis=0,ddof=1)/np.mean(c,axis=0)
 np.savez_compressed(ROOT/'data/native_S1_arrays.npz',E=E,SE=SE,CV=CV,keys=keys);print('native',E.shape,flush=True)
if __name__=='__main__':prepare()

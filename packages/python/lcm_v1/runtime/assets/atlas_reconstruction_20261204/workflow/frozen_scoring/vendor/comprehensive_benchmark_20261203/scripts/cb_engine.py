from cb_common import *
from scipy.stats import kendalltau
from sklearn.covariance import LedoitWolf
import warnings
warnings.filterwarnings('ignore',category=RuntimeWarning)
BASE=['StructureT3','Reaction','QuantificationAware','RobustCalibrated','Species','Pearson','Spearman','Kendall','Biweight','Sign','MCC','Ternary10','Ternary25','WTCS','Matched','Family6','DirectionReliability','ReferenceReliability','FixedRRF']
LEARN=['NoiseZ','ReliabilityLipid','ControlVariance','IDF','Specificity','Information','ReliabilitySpecificity','Biochemical','SparseRepro30','SparseStrength30','SparseSpecific30','SparseInfo15','SparseInfo30','SparseInfo60','Random30','BackgroundGlobal','BackgroundSource','BackgroundMatched','BackgroundPC1','CovarianceShrink','DiagonalMetric','ReferenceMean','ReferenceMedian','ReferenceDirection','ReferenceConserved','ReferenceContext','Reciprocal']
ALL=BASE+LEARN

def nmean(x,axis=0):
 c=np.isfinite(x).sum(axis=axis);return np.divide(np.nansum(x,axis=axis),c,out=np.full(np.shape(c),np.nan),where=c>0)
def wc(x,w):
 ok=np.isfinite(x);return np.divide(np.nansum(x*w[:,None],axis=0),np.sum(ok*w[:,None],axis=0),out=np.full(x.shape[1],np.nan),where=np.sum(ok*w[:,None],axis=0)>0)
def corr(x,y):return safe_cos(x-x.mean(),y-y.mean())
def ranksim(x,y):return corr(rankdata(x),rankdata(y))
def biweight(x,y):
 mx,my=np.median(x),np.median(y);dx=np.median(np.abs(x-mx));dy=np.median(np.abs(y-my))
 if min(dx,dy)<=1e-14:return np.nan
 ux=(x-mx)/(9*dx);uy=(y-my)/(9*dy);a=(x-mx)*np.where(np.abs(ux)<1,(1-ux*ux)**2,0);b=(y-my)*np.where(np.abs(uy)<1,(1-uy*uy)**2,0);return safe_cos(a,b)
def rankunit(z):
 out=np.full(len(z),np.nan);ok=np.isfinite(z)
 if ok.any():out[ok]=(rankdata(z[ok])-0.5)/ok.sum()
 return out

def rrf(arr):
 cols=[]
 for z in arr:
  out=np.full(len(z),np.nan);ok=np.isfinite(z)
  if ok.any():out[ok]=1/(60+rankdata(-z[ok]))
  cols.append(out)
 return nmean(np.array(cols),axis=0)

def context(text):
 t=text.lower()
 for k,words in [('plasma',['plasma','serum']),('brain',['brain','glia','cortex','neural','neuron','hypothal']),('liver',['liver','hepat','huh7']),('adipose',['adipo','fat','vat','sat']),('muscle',['muscle','cardiac']),('cells',['cell','hela','hct116','hek293','meljuso'])]:
  if any(w in t for w in words):return k
 return 'other'

class Engine:
 def __init__(self):
  self.oo,self.a=load();zz=np.load(ROOT/'data/unified_pairs.npz');self.z={k:zz[k] for k in zz.files};z=np.load(ROOT/'data/native_S1_arrays.npz');self.E=z['E'];self.SE=z['SE'];self.CV=z['CV'];self.keys=z['keys'];self.qs=self.z['query_indices'].astype(int).tolist();self.refs=self.z['reference_indices'].astype(int).tolist();self.qh={q:i for i,q in enumerate(self.qs)};extra=np.load(ROOT/'data/fixed_extras.npz');self.extra={k:extra[k] for k in extra.files};self.sources=self.a.source_family_id.to_numpy();self.targets=self.a.strict_genetic_target.to_numpy();self.tax=self.a.taxid.to_numpy();self.ctx=np.array([context(x) for x in self.a.context]);self.n=len(self.oo);self.f=len(self.keys)
  pr=pd.read_csv(V/'results/active_profile_quality_registry.csv').set_index('profile_id');fp=pd.read_csv(V/'results/active_fingerprint_quality_registry.csv').set_index(['profile_id','fingerprint_id']);self.admit={p:np.zeros(self.n,bool) for p in ['Full','Extended','Core','Direction','Magnitude']};self.allowed={p:np.zeros((self.n,42),bool) for p in self.admit};self.rel=np.ones(self.n)
  for j in self.refs:
   pid=self.a.iloc[j].profile_id;row=pr.loc[pid];self.admit['Full'][j]=True
   for name,field in [('Extended','extended_qualified'),('Core','core_qualified'),('Direction','direction_qualified'),('Magnitude','magnitude_qualified')]:self.admit[name][j]=bool(row[field])
   for h,f in enumerate(FIDS):
    r=fp.loc[(pid,f)];self.allowed['Full'][j,h]=True
    for name in ['Extended','Core','Direction','Magnitude']:
     b=bool(r.measurement_eligible) and (r.tier=='A' if name=='Core' else r.tier in ['A','B'])
     if name=='Direction':b=b and bool(r.direction_gate_pass)
     if name=='Magnitude':b=b and bool(r.magnitude_gate_pass)
     self.allowed[name][j,h]=b
   val=pd.to_numeric(row.get('magnitude_cosine',np.nan),errors='coerce');self.rel[j]=max(0.,val) if np.isfinite(val) else 1.
  self.s1=FIDS.index('S1');self.trainbase=np.array([j for j in self.refs if self.admit['Extended'][j] and self.allowed['Extended'][j,self.s1]])
  self.pair_indices={}
  for qi in self.qs:
   for j in self.refs:
    if self.sources[qi]==self.sources[j]:continue
    ix=np.flatnonzero(np.isfinite(self.E[qi])&np.isfinite(self.E[j]));
    if len(ix)>=15:self.pair_indices[(qi,j)]=ix
  self.random=np.array([int(hashlib.sha256(('20261203|'+str(k)).encode()).hexdigest()[:10],16) for k in self.keys],float)
  self.bio=np.array([2. if str(k).startswith(('Cer ','SM ','HexCer ','LPC ','LPE ','PI ')) or any(z in str(k) for z in ['16:0','18:0','18:1','20:4','22:6']) else 1. for k in self.keys])
  self.statscache={};self.fixedcache={};self.foldcount=[]
  old=np.load(P/'breakthrough_20261202/data/pair_arrays_v3.npz')['score'];self.RR=np.full((self.n,self.n),np.nan);self.RR[:342,:342]=old[:,:,mr.VM['S1']];present=np.isfinite(self.E).astype(np.uint16);self.RSupport=present@present.T
  for i in self.refs:
   for j in self.refs:
    if i<342 and j<342:continue
    good=np.isfinite(self.E[i])&np.isfinite(self.E[j]);self.RR[i,j]=safe_cos(self.E[i,good],self.E[j,good])
 def refs_for(self,excluded,policy='Extended',q=None):return [j for j in self.refs if self.admit[policy][j] and self.sources[j] not in excluded and (q is None or self.sources[j]!=self.sources[q])]
 def train_stats(self,excluded,exclude_target=None):
  key=(tuple(sorted(excluded)),exclude_target)
  if key in self.statscache:return self.statscache[key]
  ids=[j for j in self.trainbase if self.sources[j] not in excluded and (exclude_target is None or self.targets[j]!=exclude_target)];frame=pd.DataFrame(self.E[ids]);frame['target']=self.targets[ids];frame['source']=self.sources[ids];doc=frame.groupby(['target','source']).mean();G=doc.to_numpy();gt=np.array(doc.index.get_level_values(0));gs=np.array(doc.index.get_level_values(1));N=np.isfinite(G).sum(axis=0);srcN=np.array([len(set(gs[np.isfinite(G[:,f])])) for f in range(self.f)])
  _,inv,count=np.unique(gt,return_inverse=True,return_counts=True);w=1/count[inv];global_rate=float(np.nansum((np.abs(G)>.25)*w[:,None])/np.sum(np.isfinite(G)*w[:,None])) if len(G) else .5;opp=np.sum(np.isfinite(G)*w[:,None],axis=0);response=np.sum((np.abs(G)>.25)*w[:,None],axis=0);freq=(response+5*global_rate)/(opp+5);idf=np.clip(1-np.log(np.maximum(freq,.05)),1/3,3)
  sw=np.array([1/np.sum(gs==s) for s in gs]);bg=wc(G,sw);bg=np.nan_to_num(bg,nan=0.) # zero is fallback transformation only for a lipid unobserved in training;not measurement imputation
  cvframe=pd.DataFrame(self.CV[ids]);cvframe['target']=self.targets[ids];cvframe['source']=self.sources[ids];cvdocs=cvframe.groupby(['target','source']).median().groupby('source').median();cv=np.nanmedian(cvdocs.to_numpy(),axis=0);anal=1/(1+np.nan_to_num(cv,nan=1.)**2);anal=(N*anal+5*.5)/(N+5);seframe=pd.DataFrame(self.SE[ids]);seframe['target']=self.targets[ids];seframe['source']=self.sources[ids];sedocs=seframe.groupby(['target','source']).median().groupby('source').median();se=np.nanmedian(sedocs.to_numpy(),axis=0);sef=float(np.nanmedian(se[np.isfinite(se)&(se>0)])) if np.any(np.isfinite(se)&(se>0)) else .25;sef=max(sef,.05);se=np.where(np.isfinite(se),se,sef);control=np.clip((np.nanmedian(se**2)+sef**2)/(se**2+sef**2),1/3,3)
  same=np.zeros(self.f);pairs=np.zeros(self.f);pdiff=np.zeros(self.f);within=np.zeros(self.f);wn=np.zeros(self.f);geneMeans=[]
  for t in np.unique(gt):
   g=G[gt==t];geneMeans.append(nmean(g));
   if len(g)<2:continue
   mu=nmean(g);ok=np.isfinite(g);within+=np.nansum((g-mu)**2,axis=0);wn+=ok.sum(axis=0)
   for i in range(len(g)):
    for j in range(i):
     good=np.isfinite(g[i])&np.isfinite(g[j]);pairs+=good;same+=good*(g[i]*g[j]>0);pdiff+=np.where(good,(g[i]-g[j])**2,0)
  cons=(same+2.5)/(pairs+5);gm=np.array(geneMeans);between=np.nanvar(gm,axis=0);win=np.divide(within,wn,out=np.full(self.f,np.nan),where=wn>0);prior=float(np.nanmedian(between)) if np.isfinite(between).any() else .1;prior=max(prior,.01);specific=(between+prior)/(np.nan_to_num(win,nan=prior)+prior);specific=1+(np.clip(specific,1/3,3)-1)*pairs/(pairs+5);specific=np.nan_to_num(specific,nan=1.);information=np.clip(idf*(.5+cons)*(.5+anal),1/3,3);metric=np.clip((2*between+5*prior)/(np.divide(pdiff,np.maximum(pairs,1))+5*prior),1/3,3);metric=np.where(pairs>0,np.nan_to_num(metric,nan=1.),1.);idf=np.where(N>0,idf,1.);information=np.where(N>0,information,1.)
  sourcebg={s:wc(G[gs==s],np.ones(np.sum(gs==s))) if len(set(gt[gs==s]))>=5 else bg for s in np.unique(gs)};sourcebg={s:np.where(np.isfinite(v),v,bg) for s,v in sourcebg.items()};strength=np.nanmedian(np.abs(G),axis=0);strength=np.nan_to_num(strength,nan=0.)
  # A single fold-trained shared component on atmost60well-observed features.
  good=np.flatnonzero((srcN>=2)&(N>=5));choose=good[np.argsort(information[good],kind='stable')[-60:]];loading=np.zeros(self.f)
  if len(choose)>=15 and len(G)>=10:
   Z=G[:,choose].copy();med=np.nanmedian(Z,axis=0);Z=np.where(np.isfinite(Z),Z,med);Z=Z-Z.mean(axis=0);_,_,vv=np.linalg.svd(Z,full_matrices=False);loading[choose]=vv[0]
  st=dict(ids=ids,G=G,gt=gt,gs=gs,N=N,source_count=srcN,opportunity=opp,response=response,freq=freq,idf=idf,bg=bg,anal=anal,se=se,sefloor=sef,control=control,pairs=pairs,cons=cons,specific=specific,information=information,metric=metric,sourcebg=sourcebg,strength=strength,loading=loading,cov={},excluded=tuple(excluded))
  self.statscache[key]=st
  if len(self.statscache)>20:self.statscache.pop(next(iter(self.statscache)))
  return st
 def aggregate(self,refs,values,how='mean',weights=None):
  vals=np.asarray(values);vals=vals[:,None] if vals.ndim==1 else vals;d=pd.DataFrame(vals);d['target']=self.targets[refs];d['source']=self.sources[refs]
  if weights is not None:
   d['w']=np.where(np.isfinite(vals[:,0]),weights,0.);d['wx']=np.where(np.isfinite(vals[:,0]),vals[:,0]*weights,0.);g=d.groupby(['target','source']).agg(num=('wx','sum'),den=('w','sum'),meanw=('w','mean'));g['value']=g.num/g.den.replace(0,np.nan);g['num2']=g.value*g.meanw;gg=g.groupby('target').agg(num=('num2','sum'),den=('meanw','sum'));v=(gg.num/gg.den.replace(0,np.nan)).to_frame(0)
  else:
   g=d.groupby(['target','source']).mean();v=g.groupby('target').median() if how=='median' else g.groupby('target').mean()
  return v.index.tolist(),v.to_numpy()
 def fixed_pairs(self,qi):
  if qi in self.fixedcache:return self.fixedcache[qi]
  out=np.full((self.n,5),np.nan)
  for j in self.refs:
   ix=self.pair_indices.get((qi,j))
   if ix is None:continue
   x,y=self.E[qi,ix],self.E[j,ix];out[j]=[safe_cos(x,y),corr(x,y),ranksim(x,y),kendalltau(x,y).statistic,biweight(x,y)]
  self.fixedcache[qi]=out;return out
 def raw_gene(self,qi,excluded=()):
  refs=self.refs_for(excluded,'Extended',qi);M=self.z['mag'][self.qh[qi],refs].copy();M[~self.allowed['Extended'][refs]]=np.nan;ts,gm=self.aggregate(refs,M);return ts,gm
 def predict(self,qi,excluded=(),policy='Extended',learn=True,exclude_target=None):
  h=self.qh[qi];refs=self.refs_for(excluded,policy,qi);M=self.z['mag'][h,refs].copy();M[~self.allowed[policy][refs]]=np.nan;ts,gm=self.aggregate(refs,M);s1allowed=self.allowed[policy][refs,self.s1];fixed=self.fixed_pairs(qi)[refs].copy();fixed[~s1allowed]=np.nan;_,gf=self.aggregate(refs,fixed);sig=self.z['sign'][h,refs].copy();sig[~s1allowed]=np.nan;_,gd=self.aggregate(refs,sig);ma=self.z['matched'][h,refs].copy();# same10fixedviews mapped explicitIDs
  ma[~self.allowed[policy][np.ix_(refs,[FIDS.index(f) for f in VIEWS])]]=np.nan;_,gma=self.aggregate(refs,ma);wv=self.z['wt'][h,refs].copy();wv[~s1allowed]=np.nan;_,gw=self.aggregate(refs,wv)
  _,gquant=self.aggregate(refs,self.extra['quant'][h,refs]);_,gr=self.aggregate(refs,self.extra['reaction'][h,refs]);
  models=dict(zip(['Species','Pearson','Spearman','Kendall','Biweight'],gf.T));models.update(Sign=gd[:,0],Ternary10=gd[:,1],Ternary25=gd[:,2],MCC=gd[:,3],DirectionReliability=gd[:,4],WTCS=gw[:,0],Matched=rankfusion(gma,[[0],[1,2,3],[4,5,6,7,8,9]]));families=[]
  for ids in lcm.FAMILIES.values():families.append([FIDS.index(f) for f in ids if f!='T4'])
  models['StructureT3']=gm[:,FIDS.index('T3')];models['Reaction']=nmean(gr,axis=1);models['QuantificationAware']=rankfusion(gquant,[[0],[1],[2]])
  from enrichment import signed_background
  sr=self.a.iloc[refs][['source_family_id','perturbation_type','strict_genetic_target']].rename(columns={'strict_genetic_target':'exact_target_key'}).reset_index(drop=True);cl=np.array([len({str(self.keys[k]).split()[0] for k in self.pair_indices.get((qi,j),[])}) for j in refs]);cal,_=signed_background(fixed[:,0],sr,self.z['support'][h,refs],cl);_,gc=self.aggregate(refs,cal);models['RobustCalibrated']=gc[:,0]
  models['Family6']=rankfusion(gm,families);_,rv=self.aggregate(refs,fixed[:,0],weights=self.rel[refs]);models['ReferenceReliability']=rv[:,0];models['FixedRRF']=rrf([models[m] for m in ['Species','Spearman','Matched']])
  if learn:
   st=self.train_stats(excluded,exclude_target);pair=np.full((len(refs),len(LEARN)),np.nan);pos={k:i for i,k in enumerate(LEARN)};maskmatched=np.isfinite(self.E[qi,st['ids']]).sum(axis=1)>=15 if False else None
   matchdocs=np.sum(np.isfinite(st['G'])&np.isfinite(self.E[qi]),axis=1)>=15;matched_bg=wc(st['G'][matchdocs],np.ones(matchdocs.sum())) if matchdocs.sum()>=5 and len(set(st['gs'][matchdocs]))>=2 else st['bg'];matched_bg=np.where(np.isfinite(matched_bg),matched_bg,st['bg']);covcount=0;fallback=0
   for r,j in enumerate(refs):
    ix=self.pair_indices.get((qi,j))
    if ix is None or not s1allowed[r]:continue
    x=self.E[qi,ix];y=self.E[j,ix];se1=self.SE[qi,ix];se2=self.SE[j,ix];floor=st['sefloor'];sx=np.where(np.isfinite(se1),se1,floor);sy=np.where(np.isfinite(se2),se2,floor);z1=x/np.sqrt(sx*sx+floor*floor);z2=y/np.sqrt(sy*sy+floor*floor);pair[r,pos['NoiseZ']]=safe_cos(z1,z2)
    rq,_=confidence(x,se1);rr,_=confidence(y,se2);pw=np.sqrt(rq*rr)*st['anal'][ix];pair[r,pos['ReliabilityLipid']]=safe_cos(x,y,np.clip(pw,.05,3))
    for name,wt in [('ControlVariance',st['control']),('IDF',st['idf']),('Specificity',st['specific']),('Information',st['information']),('ReliabilitySpecificity',np.sqrt(st['specific']*st['anal'])),('Biochemical',self.bio),('DiagonalMetric',st['metric'])]:pair[r,pos[name]]=safe_cos(x,y,np.clip(wt[ix],1/3,3))
    for name,wt,k in [('SparseRepro30',st['cons'],30),('SparseStrength30',st['strength'],30),('SparseSpecific30',st['specific'],30),('SparseInfo15',st['information'],15),('SparseInfo30',st['information'],30),('SparseInfo60',st['information'],60),('Random30',self.random,30)]:
     eligible=np.ones(len(ix),bool) if name=='Random30' else (st['N'][ix]>=5)&(st['source_count'][ix]>=2)
     if name in ['SparseRepro30','SparseSpecific30']:eligible &= st['pairs'][ix]>=1
     pool=np.flatnonzero(eligible)
     take=pool[np.argsort(wt[ix[pool]],kind='stable')[-min(k,len(pool)):]] if len(pool)>=15 else np.arange(len(ix));pair[r,pos[name]]=safe_cos(x[take],y[take])
    bg=st['bg'][ix];pair[r,pos['BackgroundGlobal']]=safe_cos(x-bg,y-bg);sb=st['sourcebg'].get(self.sources[j],st['bg'])[ix];pair[r,pos['BackgroundSource']]=safe_cos(x-bg,y-sb);mb=matched_bg[ix];pair[r,pos['BackgroundMatched']]=safe_cos(x-mb,y-mb)
    ld=st['loading'][ix];den=ld@ld;a=x-bg;b=y-bg;pair[r,pos['BackgroundPC1']]=safe_cos(a-ld*(a@ld)/den,b-ld*(b@ld)/den) if den>1e-12 else safe_cos(a,b)
    ci=ix[np.argsort(st['information'][ix],kind='stable')[-min(30,len(ix)):]];ck=tuple(ci.tolist())
    if ck not in st['cov']:
     Z=st['G'][:,ci];keep=np.isfinite(Z).mean(axis=1)>=.8
     if keep.sum()>=10 and len(set(st['gs'][keep]))>=2:
      Z=Z[keep];med=np.nanmedian(Z,axis=0);Z=np.where(np.isfinite(Z),Z,med);cov=LedoitWolf().fit(Z).covariance_;cov=.9*np.diag(np.diag(cov))+.1*cov;val,U=np.linalg.eigh(cov+np.eye(len(ci))*.01);st['cov'][ck]=(U*(1/np.sqrt(np.maximum(val,.01))))@U.T
     else:st['cov'][ck]=None
    W=st['cov'][ck]
    if W is None:pair[r,pos['CovarianceShrink']]=fixed[r,0];fallback+=1
    else:pair[r,pos['CovarianceShrink']]=safe_cos((self.E[qi,ci]-st['bg'][ci])@W,(self.E[j,ci]-st['bg'][ci])@W);covcount+=1
    pair[r,pos['ReferenceContext']]=fixed[r,0] # gene-level context weights applied below
   _,gg=self.aggregate(refs,pair)
   for k,m in enumerate(LEARN):models[m]=gg[:,k]
   # Source and target balanced reference consensus on a truly common measured panel.
   for tix,t in enumerate(ts):
    js=[j for j in refs if self.targets[j]==t and self.allowed[policy][j,self.s1]];sources=sorted(set(self.sources[js]));g=[]
    for s in sources:g.append(nmean(self.E[[j for j in js if self.sources[j]==s]]))
    if len(g)<2:
     for m in ['ReferenceMean','ReferenceMedian','ReferenceDirection','ReferenceConserved']:models[m][tix]=models['Species'][tix]
     continue
    g=np.array(g);shared=np.flatnonzero(np.isfinite(g).all(axis=0)&np.isfinite(self.E[qi]))
    for name in ['ReferenceMean','ReferenceMedian','ReferenceDirection','ReferenceConserved']:models[name][tix]=models['Species'][tix]
    if len(shared)<15:continue
    xx=self.E[qi,shared];G=g[:,shared];# common-panel relative remodeling is the interpretable cross-estimand route
    xx=xx-xx.mean();G=G-G.mean(axis=1)[:,None];models['ReferenceMean'][tix]=safe_cos(xx,G.mean(axis=0));models['ReferenceMedian'][tix]=safe_cos(xx,np.median(G,axis=0));agree=np.mean(np.sign(G),axis=0);sel=agree!=0
    if sel.sum()>=15:models['ReferenceDirection'][tix]=float(np.mean(np.sign(xx[sel])*np.sign(agree[sel])))
    if len(g)>=3:
     sel=np.abs(agree)>=1/3
     if sel.sum()>=15:models['ReferenceConserved'][tix]=safe_cos(xx[sel],np.median(G,axis=0)[sel])
   cw=np.array([2. if self.tax[j]==self.tax[qi] and self.ctx[j]==self.ctx[qi] else 1. for j in refs]);_,ctx=self.aggregate(refs,fixed[:,0],weights=cw);models['ReferenceContext']=ctx[:,0]
   # Reverse rank is measured against training documents,not known query target.
   # Reference signature/background cosine uses fold training effects on observed overlaps only.
   rev=[]
   for j in refs:
    val=fixed[refs.index(j),0]
    if not np.isfinite(val):rev.append(np.nan);continue
    ks=np.array(st['ids'],int);eligible=(self.sources[ks]!=self.sources[j])&(self.targets[ks]!=self.targets[j]);bins=np.digitize(self.RSupport[ks,j],[15,30,60]);targetbin=np.digitize(self.RSupport[qi,j],[15,30,60]);null=self.RR[ks,j];null=null[eligible&(bins==targetbin)&np.isfinite(null)];rev.append((np.sum(null<val)+.5*np.sum(null==val)+.5)/(len(null)+1) if len(null)>=5 else np.nan)
   _,rev=self.aggregate(refs,np.array(rev));models['Reciprocal']=rrf([models['Species'],rev[:,0]])
   self.foldcount.append(dict(query_id=self.a.iloc[qi].profile_id,excluded=';'.join(sorted(excluded)),training_documents=len(st['G']),training_sources=len(set(st['gs'])),covariance_supported_pairs=covcount,covariance_fallback_pairs=fallback))
  # Models never activate a gene without any input evidence;rankfusion NA remains NA.
  return dict(targets=ts,models=models,features42=gm,refs=refs,support=self.z['support'][h,refs],baseline_active=np.isfinite(models['Species']))

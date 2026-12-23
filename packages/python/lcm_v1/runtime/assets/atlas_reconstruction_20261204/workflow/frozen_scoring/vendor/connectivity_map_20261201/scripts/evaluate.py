from lcm import *
from scipy.stats import rankdata
from scipy.optimize import nnls
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from collections import Counter
import warnings
warnings.filterwarnings('ignore',category=RuntimeWarning)
PROTO=json.loads((ROOT/'config/protocol.json').read_text());ALGS=['A1_species','A2_bins','A3_equal_families','A3_species_priority','A4_family_subset','A5_nonnegative_six_family','A6_regularized_42','A7_pairwise_linear'];FAM=list(FAMILIES)
REG=None;SIM=None;LABELS=None

def init():
 global REG,SIM,LABELS
 REG=pd.read_csv(R/'updated_reference_registry.csv',keep_default_na=False,dtype={'taxid':str});p=D/'pair_similarity_arrays64.npz'
 if not p.exists():
  v=pd.read_parquet(R/'complete_candidate_reference_scores.parquet',columns=['query_index','reference_index','fingerprint_id','similarity']);a=np.full((len(REG),len(REG),len(IDS)),np.nan,np.float64);a[v.query_index.to_numpy(),v.reference_index.to_numpy(),v.fingerprint_id.map({f:i for i,f in enumerate(IDS)}).to_numpy()]=v.similarity.to_numpy();np.savez_compressed(p,similarity=a)
 SIM=np.load(p)['similarity'];LABELS=json.loads((ROOT/'config/biological_labels.json').read_text())

def safe_mean(a,axis=0):
 n=np.isfinite(a).sum(axis=axis);s=np.nansum(a,axis=axis);return np.divide(s,n,out=np.full_like(s,np.nan,dtype=float),where=n>0)

def make_query(qi,allowed_sources):
 ref=REG[REG.eligible.astype(bool)&REG.primary_genetic_query.astype(bool)&REG.source_family_id.isin(allowed_sources)&REG.source_family_id.ne(REG.iloc[qi].source_family_id)];targets=sorted(ref.exact_target_key.unique());tj={t:i for i,t in enumerate(targets)};by={t:[] for t in targets};ranks={t:[] for t in targets};nsource={t:[] for t in targets}
 for src,g in ref.groupby('source_family_id'):
  genes=sorted(g.exact_target_key.unique());v=np.array([safe_mean(SIM[qi,g[g.exact_target_key.eq(t)].profile_index.astype(int).to_numpy(),:],axis=0) for t in genes]);p=np.full(v.shape,np.nan)
  for j in range(len(IDS)):
   good=np.isfinite(v[:,j]);n=good.sum()
   if n:p[good,j]=1-2*(rankdata(-v[good,j],method='average')-.5)/n
  for i,t in enumerate(genes):by[t].append(v[i]);ranks[t].append(p[i])
 raw=np.array([safe_mean(np.array(by[t]),axis=0) for t in targets]);x=np.array([safe_mean(np.array(ranks[t]),axis=0) for t in targets]);best=[]
 for t in targets:
  a=np.array(ranks[t]);pp=(1-a)/2;count=np.isfinite(pp).sum(axis=0);minimum=np.nanmin(pp,axis=0);best.append(1-2*np.minimum(1,minimum*count))
 best=np.array(best);valid=np.isfinite(x).any(axis=1);positive=tj.get(REG.iloc[qi].exact_target_key);return dict(qi=qi,query_id=REG.iloc[qi].profile_id,source=REG.iloc[qi].source_family_id,target=REG.iloc[qi].exact_target_key,targets=targets,raw=raw,x=x,best=best,valid=valid,positive=positive,ref_indices=ref.profile_index.astype(int).to_numpy())

@functools.lru_cache(maxsize=12)
def training(excluded_tuple):
 sources=sorted(set(REG.source_family_id[REG.eligible.astype(bool)])-set(excluded_tuple));qq=[]
 for i,row in REG.iterrows():
  if row.source_family_id in sources and row.eligible and row.primary_genetic_query:qq.append(make_query(i,sources))
 return qq

def family_matrix(q,agg):
 a=q['x'] if agg=='mean' else q['best'];z=np.column_stack([safe_mean(a[:,[IDS.index(f) for f in FAMILIES[g]]],axis=1) for g in FAM]);return z

def query_weights(qq):
 good=[q for q in qq if q['positive'] is not None and q['valid'][q['positive']]];st=Counter((q['source'],q['target']) for q in good);source_targets={s:len({q['target'] for q in good if q['source']==s}) for s in {q['source'] for q in good}};N=len(st)
 return good,{id(q):N/(max(1,len(source_targets))*source_targets[q['source']]*st[(q['source'],q['target'])]) for q in good}

def fit(algorithm,param,qq):
 alg=algorithm;agg=param.get('agg','mean');good,qw=query_weights(qq);ns=len({q['source'] for q in good});nt=len({q['target'] for q in good});model=dict(algorithm=alg,param=param,fallback=False,training_sources=ns,training_targets=nt)
 if alg in ['A5_nonnegative_six_family','A6_regularized_42','A7_pairwise_linear'] and (ns<3 or nt<5):model.update(fallback=True,fallback_reason='fewerthan3sourcesor5targets;prespecifiedspeciespriority');return model
 if alg=='A5_nonnegative_six_family':
  xx=[];ww=[]
  for q in good:
   z=np.nan_to_num(family_matrix(q,agg));p=q['positive'];bad=np.flatnonzero(q['valid']&(np.arange(len(z))!=p))
   if len(bad):xx.extend(z[p]-z[bad]);ww.extend([qw[id(q)]/len(bad)]*len(bad))
  xx=np.array(xx);w=np.sqrt(np.array(ww));lam=param['lambda'];A=np.r_[xx*w[:,None],np.sqrt(lam)*np.eye(6)];b=np.r_[w,np.zeros(6)];coef=nnls(A,b)[0];model['coef']=coef;return model
 if alg not in ['A6_regularized_42','A7_pairwise_linear']:return model
 xx=[];yy=[];ww=[]
 for q in good:
  z=q['x'] if agg=='mean' else q['best'];mask=np.isfinite(z).astype(float);x=np.column_stack([np.nan_to_num(z),mask]);p=q['positive'];bad=np.flatnonzero(q['valid']&(np.arange(len(x))!=p))
  if not len(bad):continue
  w=qw[id(q)]
  if alg=='A7_pairwise_linear':
   diff=x[p]-x[bad];xx.extend(diff);xx.extend(-diff);yy.extend([1]*len(bad)+[0]*len(bad));ww.extend([w/(2*len(bad))]*(2*len(bad)))
  else:xx.append(x[p]);xx.extend(x[bad]);yy.append(1);yy.extend([0]*len(bad));ww.append(w);ww.extend([w/len(bad)]*len(bad))
 if not xx:model.update(fallback=True,fallback_reason='no usable pairs');return model
 clf=LogisticRegression(C=param['C'],penalty=param.get('penalty','l2'),solver='liblinear',fit_intercept=alg!='A7_pairwise_linear',max_iter=2000,random_state=20261201);clf.fit(np.array(xx),np.array(yy),sample_weight=np.array(ww));model['coef']=clf.coef_[0];model['intercept']=float(clf.intercept_[0]) if clf.fit_intercept else 0.;return model

def score(q,m):
 alg=m['algorithm'];p=m['param'];agg=p.get('agg','mean');z=np.nan_to_num(family_matrix(q,agg));x=q['x'] if agg=='mean' else q['best'];valid=q['valid'].copy()
 if m.get('fallback'):s=z@np.array([.5,.1,.1,.1,.1,.1])
 elif alg=='A1_species':s=q['raw'][:,IDS.index('S1')].copy();valid=np.isfinite(s)
 elif alg=='A2_bins':s=q['raw'][:,IDS.index('T1')].copy();valid=np.isfinite(s)
 elif alg=='A3_equal_families':s=z.mean(axis=1)
 elif alg=='A3_species_priority':s=z@np.array([.5,.1,.1,.1,.1,.1])
 elif alg=='A4_family_subset':s=z[:,[FAM.index(g) for g in p['families']]].mean(axis=1)
 elif alg=='A5_nonnegative_six_family':s=z@m['coef']
 else:s=np.column_stack([np.nan_to_num(x),np.isfinite(x).astype(float)])@m['coef']+m.get('intercept',0)
 return np.where(valid,s,np.nan)

def rank_stats(s,positive):
 ok=np.isfinite(s);n=int(ok.sum());v=s[positive] if positive is not None else np.nan
 if not np.isfinite(v):return dict(rank=np.nan,MRR=0.,Top1=0.,Top3=0.,Top5=0.,Top10=0.,Top20=0.,margin=np.nan,scorable_positive=False,scorable_candidates=n,tie_size=0)
 above=int(np.sum(s[ok]>v+1e-12));ties=int(np.sum(np.isclose(s[ok],v,atol=1e-12,rtol=0)));ties=max(1,ties);rec=sum(1/j for j in range(above+1,above+ties+1))/ties;bad=np.delete(s,positive);best=np.nanmax(bad) if np.isfinite(bad).any() else np.nan
 return dict(rank=above+(ties+1)/2,MRR=rec,**{'Top'+str(k):float(np.clip((k-above)/ties,0,1)) for k in [1,3,5,10,20]},margin=v-best,scorable_positive=True,scorable_candidates=n,tie_size=ties)

def record(q,m,method,outer):
 s=score(q,m);v=rank_stats(s,q['positive']);known=q['positive'] is not None;cov=int(q['valid'].sum());return dict(query_id=q['query_id'],query_index=q['qi'],query_source=q['source'],target=q['target'],method=method,outer_source=outer,known_target=known,candidate_genes=len(q['targets']),reference_profiles=len(q['ref_indices']),potential_any_fingerprint_positive=bool(q['positive'] is not None and q['valid'][q['positive']]),max_score=float(np.nanmax(s)) if np.isfinite(s).any() else np.nan,selected_algorithm=m['algorithm'],fallback=m.get('fallback',False),**v)

def objective(rows):
 d=pd.DataFrame(rows);d=d[d.known_target]
 if d.empty:return (-1.,-1.)
 return float(d.groupby('target').Top10.mean().mean()),float(d.groupby('target').MRR.mean().mean())

def params(alg):
 if alg in ['A1_species','A2_bins','A3_equal_families','A3_species_priority']:return [dict(agg='mean')]
 if alg=='A4_family_subset':return [dict(agg=a,families=g) for a in ['mean','best'] for g in PROTO['family_combinations']]
 if alg=='A5_nonnegative_six_family':return [dict(agg=a,**{'lambda':l}) for a in ['mean','best'] for l in [1,10]]
 if alg=='A6_regularized_42':return [dict(agg=a,C=c,penalty=p) for a in ['mean','best'] for c in [.1,1] for p in ['l1','l2']]
 return [dict(agg=a,C=c,penalty='l2') for a in ['mean','best'] for c in [.1,1]]

def biological_accuracy(q,s,kind):
 membership=LABELS['family_membership' if kind=='family' else 'pathway_membership'];qsets=set(membership.get(q['target'],[]));candidate_sets=[set(membership.get(t,[])) for t in q['targets']];positive=[i for i,x in enumerate(candidate_sets) if qsets&x]
 if len(positive)<2:return None
 best=min((rank_stats(s,i)['rank'],i) for i in positive if np.isfinite(s[i])) if any(np.isfinite(s[i]) for i in positive) else (np.nan,None)
 return rank_stats(s,best[1]) if best[1] is not None else rank_stats(s,None)

def run():
 init();pin=ROOT/'config/model_protocol_freeze.json';files=[Path(__file__),ROOT/'scripts/annotations.py',ROOT/'config/biological_labels.json'];hashes={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
 if pin.exists():assert json.loads(pin.read_text())['files']==hashes
 else:pin.write_text(json.dumps(dict(files=hashes,status='before nested/full-library prediction outcomes;fixed families,C grid,and labels',utc=datetime.datetime.now(datetime.timezone.utc).isoformat()),indent=2))
 sources=sorted(set(REG.loc[REG.eligible.astype(bool),'source_family_id']));results=[];rankrows=[];selection=[];weightrows=[];innerrows=[];ablate=[];bio=[];frozen_models={}
 modelcache={}
 def trainmodel(excluded,alg,p):
  key=(tuple(sorted(excluded)),alg,json.dumps(p,sort_keys=True))
  if key not in modelcache:modelcache[key]=fit(alg,p,training(tuple(sorted(excluded))))
  return modelcache[key]
 for outer in sources:
  remaining=[s for s in sources if s!=outer];chosen={};validsets={h:[make_query(i,[s for s in remaining if s!=h]) for i,r in REG.iterrows() if r.eligible and r.primary_genetic_query and r.source_family_id==h] for h in remaining}
  for alg in ALGS:
   evaluated=[]
   for p in params(alg):
    rows=[]
    for inner,qq in validsets.items():
     m=trainmodel([outer,inner],alg,p);rows.extend(record(q,m,alg,outer) for q in qq)
    obj=objective(rows);evaluated.append((obj,p));innerrows.append(dict(outer_source=outer,algorithm=alg,param=json.dumps(p),inner_target_macro_Top10=obj[0],inner_target_macro_MRR=obj[1],inner_queries=sum(r['known_target'] for r in rows)))
   best=max(range(len(evaluated)),key=lambda i:(evaluated[i][0][0],evaluated[i][0][1],-i));chosen[alg]=evaluated[best]
  selected=max(range(len(ALGS)),key=lambda i:(chosen[ALGS[i]][0][0],chosen[ALGS[i]][0][1],-i));selected_alg=ALGS[selected];models={alg:trainmodel([outer],alg,p) for alg,(obj,p) in chosen.items()};models['nested_selected']=models[selected_alg];frozen_models[outer]={k:{a:(v.tolist() if isinstance(v,np.ndarray) else v) for a,v in m.items()} for k,m in models.items()}
  qq=[make_query(i,remaining) for i,r in REG.iterrows() if r.eligible and r.primary_genetic_query and r.source_family_id==outer]
  for method,m in models.items():
   selection.append(dict(outer_source=outer,method=method,selected_algorithm=m['algorithm'],parameters=json.dumps(m['param']),fallback=m.get('fallback',False),training_sources=m['training_sources'],training_targets=m['training_targets']))
   if 'coef' in m:
    names=FAM if len(m['coef'])==6 else IDS+['mask_'+f for f in IDS];weightrows.extend(dict(outer_source=outer,method=method,feature=f,coefficient=float(c),role='missingness_indicator' if f.startswith('mask_') else 'fingerprint_or_family',parameters=json.dumps(m['param'])) for f,c in zip(names,m['coef']))
   for q in qq:
    results.append(record(q,m,method,outer));s=score(q,m);good=np.isfinite(s);rank=np.full(len(s),np.nan);inv=rank.copy()
    if good.any():rank[good]=rankdata(-s[good]);inv[good]=rankdata(s[good])
    rankrows.extend(dict(query_id=q['query_id'],query_source=outer,method=method,reference_target=t,score=s[i],rank=rank[i],inverse_rank=inv[i],same_target=t==q['target'],outer_source=outer) for i,t in enumerate(q['targets']))
    if method in ['A1_species','nested_selected']:
     for kind in ['family','pathway']:
      b=biological_accuracy(q,s,kind)
      if b is not None:bio.append(dict(query_id=q['query_id'],source=outer,method=method,endpoint=kind,**b))
    if method=='nested_selected':
     for family in FAM:
      # Fixed selected model, remove one family's input scores; no refitting or test-label selection.
      qt=dict(q);xx=q['x'].copy();bb=q['best'].copy();ii=[IDS.index(f) for f in FAMILIES[family]];xx[:,ii]=np.nan;bb[:,ii]=np.nan;qt.update(x=xx,best=bb)
      if m['algorithm']=='A1_species' and family=='G1':ss=np.full(len(s),np.nan)
      elif m['algorithm']=='A2_bins' and family=='G6':ss=np.full(len(s),np.nan)
      else:ss=score(qt,m)
      a=rank_stats(ss,q['positive']);ablate.append(dict(query_id=q['query_id'],source=outer,target=q['target'],known_target=q['positive'] is not None,removed_family=family,baseline_Top10=results[-1]['Top10'],**a))
  print('outer done',outer,'selected',selected_alg,'queries',len(qq),flush=True)
  pd.DataFrame(results).to_csv(R/'per_query_prediction_results.csv',index=False);pd.DataFrame(selection).to_csv(R/'model_selection_stability.csv',index=False)
 pd.DataFrame(rankrows).to_parquet(R/'all_source_retrieval_rankings.parquet',index=False);pd.DataFrame(weightrows).to_csv(R/'learned_fingerprint_weights.csv',index=False);pd.DataFrame(innerrows).to_csv(R/'inner_validation_results.csv',index=False);pd.DataFrame(ablate).to_csv(R/'fingerprint_family_ablation.csv',index=False);pd.DataFrame(bio).to_csv(R/'biological_level_accuracy.csv',index=False);(ROOT/'config/outer_frozen_models.json').write_text(json.dumps(frozen_models,indent=2))
 # Production model is selected by source-disjoint validation over all development sources.
 candidates=[]
 for alg in ALGS:
  for p in params(alg):
   rows=[]
   for held in sources:
    m=trainmodel([held],alg,p);vv=[make_query(i,[s for s in sources if s!=held]) for i,r in REG.iterrows() if r.eligible and r.primary_genetic_query and r.source_family_id==held];rows.extend(record(q,m,alg,held) for q in vv)
   candidates.append((objective(rows),alg,p))
 ix=max(range(len(candidates)),key=lambda i:(candidates[i][0][0],candidates[i][0][1],-i));obj,alg,p=candidates[ix];m=fit(alg,p,training(tuple()));doc={a:(v.tolist() if isinstance(v,np.ndarray) else v) for a,v in m.items()};doc.update(status='frozen for future external validation;selectedonall developmentLOSO;not externally validated',selection_endpoint='target_macroTop10 thenMRR simplicitytie',inner_criterion=obj,library_profile_ids=REG[REG.eligible.astype(bool)].profile_id.tolist(),library_registry_sha256=hashlib.sha256((R/'updated_reference_registry.csv').read_bytes()).hexdigest(),species_policy='species-specific exacttargets;LipoGridhumaninferredfromGRCh38;strict exclusion sensitivity separate',input_missingness='neutral0 calibratedrank representation with explicit masks;not biologicalzeros',timestamp_utc=datetime.datetime.now(datetime.timezone.utc).isoformat());(ROOT/'config/frozen_algorithm_config.json').write_text(json.dumps(doc,indent=2));print('production frozen',alg,p,flush=True)
if __name__=='__main__':run()

from common import *
from proxy import extract_proxy,PIDS,score
from sklearn.metrics import roc_auc_score

def compare_one(a,b,fid):
 if fid in PIDS:return score(a,b,fid)
 s,keys,*rest=compare(a,b,fid)
 if np.ndim(s):s=np.asarray(s).reshape(-1)[0]
 return float(s),keys,rest[-1]

def context_group(o):
 if o['source']=='spiegel_2022':return o['id'].split('|')[0]
 return o['context']

def views(o,grid):return {**extract(o,grid),**extract_proxy(o)}

def run():
 freeze();objs=[o for o in objects() if not o['summary_only'] and o['scientific_status']=='eligible_development'];grid=structural_grid(objs);groups={};out=[];assign=[];ranks=[]
 for o in objs:groups.setdefault((o['source'],context_group(o)),[]).append(o)
 for (src,ctx),oo in groups.items():
  corep=set.intersection(*(set(o['parents']) for o in oo));corem=set.intersection(*(set(o['mols']) for o in oo));targets=sorted({o['target'] for o in oo})
  for seed in range(3):
   ha=[];hb=[];usable=[]
   for o in oo:
    z=partitions(o,seed)
    if z is None:continue
    a,b=z
    # Same unlogged molecular and parent measurements in both independent halves.
    for v in [a,b]:v['parents']={k:v['parents'][k] for k in corep};v['mols']={k:v['mols'][k] for k in corem};v['mol_meta']={k:v['mol_meta'][k] for k in corem}
    ha.append(views(a,grid));hb.append(views(b,grid));usable.append(o)
    assign.append(dict(profile_id=o['id'],source=src,split=seed,KO_A=json.dumps(a['qn']),KO_B=json.dumps(b['qn']),control_A=json.dumps(a['cn']),control_B=json.dumps(b['cn']),control_disjoint=set(a['cn']).isdisjoint(b['cn']),paired=o['paired'],n_parent_inputs=len(corep),n_molecular_inputs=len(corem),batches_blocked='batch_q' in o))
   for i,o in enumerate(usable):
    for fid in IDS+PIDS:
     scores=[]
     for j,ref in enumerate(usable):
      s,kk,reason=compare_one(ha[i].get(fid),hb[j].get(fid),fid);scores.append(s);same=o['target']==ref['target'];typ='A_same_profile_disjoint_samples' if i==j else 'B_same_target_different_clone' if same else 'C_different_target_same_context'
      out.append(dict(source=src,context=ctx,query_id=o['id'],query_target=o['target'],reference_id=ref['id'],reference_target=ref['target'],fingerprint_id=fid,split=seed,comparison=typ,similarity=s,n_features=len(kk),n_parent_inputs=len(corep),n_molecular_inputs=len(corem),reason_code=reason,controls_disjoint=True,independent_experiment=False))
     tgscore=[np.mean([scores[j] for j,r in enumerate(usable) if r['target']==t]) for t in targets];mt,rank,inv=metrics(tgscore,targets,o['target']);ranks.append(dict(query_id=o['id'],source=src,context=ctx,split=seed,fingerprint_id=fid,scheme='disjoint_half_A_to_B;includes sameprofile;technicalbiologicalrepeatdiagnostic',**mt))
  print('within done',src,ctx,len(oo),flush=True)
 d=pd.DataFrame(out);d.to_parquet(R/'within_source_complete_pair_scores.parquet',index=False);pd.DataFrame(assign).to_csv(R/'disjoint_sample_assignments.csv',index=False);pd.DataFrame(ranks).to_csv(R/'within_source_retrieval.csv',index=False)
 # Collapse repeated partitions once per actual profile pair before source summaries.
 collapsed=d.groupby(['source','context','query_id','query_target','reference_id','reference_target','fingerprint_id','comparison'],dropna=False).agg(similarity=('similarity','median'),scorable_splits=('similarity','count'),n_features=('n_features','median')).reset_index();collapsed.to_csv(R/'within_source_pair_medians.csv',index=False)
 summaries=[]
 for (src,fid,typ),g in collapsed.groupby(['source','fingerprint_id','comparison']):
  summaries.append(dict(source_family_id=src,fingerprint_id=fid,comparison=typ,profile_pairs=len(g),targets=g.query_target.nunique(),scorable_pairs=int(g.similarity.notna().sum()),coverage=g.similarity.notna().mean(),similarity_median=g.similarity.median(),similarity_q25=g.similarity.quantile(.25),similarity_q75=g.similarity.quantile(.75),statistical_unit='sourcefamily;profilepairmedians;notrepeatedsplitn'))
 pd.DataFrame(summaries).to_csv(R/'fingerprint_reproducibility_by_source.csv',index=False)
 print('within rows',len(d),flush=True)
if __name__=='__main__':run()

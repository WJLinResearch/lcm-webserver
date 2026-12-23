from common import *
from proxy import PIDS,extract_proxy,subset_vector,score
from reproducibility import views,compare_one
from cers2_validation import load as load_ASO
from profiles import contrast,annotate
import zipfile,io

def tcell():
 z=zipfile.ZipFile(PROJECT/'unified_fingerprints_20261130/data/scd2_tcell_supp.zip');d=pd.read_excel(io.BytesIO(z.read('42003_2021_2310_MOESM5_ESM.xlsx')),sheet_name='Integration',header=None);lab=d.iloc[1,2:].astype(str).to_numpy();x=d.iloc[2:,2:].apply(pd.to_numeric,errors='coerce').to_numpy(float).T;names=[]
 for n in d.iloc[2:,0].astype(str):
  if ',' in n:
   a=[annotate(p.strip()) for p in n.split(',')];keys={p['key'] for p in a if p};n=next(iter(keys)) if len(keys)==1 and all(a) else 'UNRESOLVED '+n
  names.append(n)
 out=[]
 for treatment,gene in [('SCD2ko','SCD2'),('FADS2ko','FADS2'),('ACC1ko','ACACA')]:
  qi=np.array([treatment in s for s in lab]);ci=np.array(['Ctrl' in s for s in lab]);o=contrast('scd2_tcell_2021','independent_tcell|'+gene,gene,names,x[qi],x[ci],list(lab[qi]),list(lab[ci]),'mouseTh1;author Integration lipidquantities');o.update(summary_only=False,paired=False);out.append(o)
 return out

def run():
 freeze();oo=tcell()+load_ASO()[0];grid=structural_grid(oo);out=[];assign=[]
 for o in oo:
  for seed in range(3):
   a,b=partitions(o,seed);aa=views(a,grid);bb=views(b,grid);assign.append(dict(profile_id=o['id'],source=o['source'],split=seed,KO_A=json.dumps(a['qn']),KO_B=json.dumps(b['qn']),control_A=json.dumps(a['cn']),control_B=json.dumps(b['cn']),control_disjoint=set(a['cn']).isdisjoint(b['cn']),paired=False,n_parent_inputs=len(o['parents']),n_molecular_inputs=len(o['mols']),batches_blocked=False))
   for fid in IDS+PIDS:
    s,kk,reason=compare_one(aa.get(fid),bb.get(fid),fid);out.append(dict(source=o['source'],context=o['context'],query_id=o['id'],query_target=o['target'],reference_id=o['id'],reference_target=o['target'],fingerprint_id=fid,split=seed,comparison='A_same_profile_disjoint_samples',similarity=s,n_features=len(kk),n_parent_inputs=len(o['parents']),n_molecular_inputs=len(o['mols']),reason_code=reason,controls_disjoint=True,independent_experiment=False))
 d=pd.DataFrame(out);d.to_csv(R/'additional_source_reproducibility.csv',index=False);pd.DataFrame(assign).to_csv(R/'additional_disjoint_assignments.csv',index=False)
 # Merge only into the summary, retaining the original core detailed tables unchanged.
 g=d.groupby(['source','query_id','query_target','fingerprint_id','comparison']).similarity.median().reset_index();rows=[]
 for (src,fid,typ),v in g.groupby(['source','fingerprint_id','comparison']):rows.append(dict(source_family_id=src,fingerprint_id=fid,comparison=typ,profile_pairs=len(v),targets=v.query_target.nunique(),scorable_pairs=v.similarity.notna().sum(),coverage=v.similarity.notna().mean(),similarity_median=v.similarity.median(),similarity_q25=v.similarity.quantile(.25),similarity_q75=v.similarity.quantile(.75),statistical_unit='sameprofile halfsplit;newsource descriptive;Tcell2 biologicalreplicates;not gene-specificity'))
 core=pd.read_csv(R/'fingerprint_reproducibility_by_source.csv');core=core[~core.source_family_id.isin(['scd2_tcell_2021','cers2_ASO_2021'])];pd.concat([core,pd.DataFrame(rows)],ignore_index=True).to_csv(R/'fingerprint_reproducibility_by_source.csv',index=False)
 # Previously examined T-cell source is development for the new proxies.
 refs=[o for o in objects() if o['source']=='lipogrid_2026'];tg=sorted({o['target'] for o in refs});corep=set.intersection(*(set(o['summary']) for o in refs));per=[];rankrows=[]
 for q in oo[:3]:
  kk=sorted(set(q['parents'])&corep);a=extract_proxy(fixed_panel(q,kk));rr=[extract_proxy(fixed_panel(r,kk)) for r in refs]
  for fid in PIDS:
   common=sorted(set.intersection(*(set(r[fid]['keys']) if fid in r else set() for r in rr)));aa=subset_vector(a.get(fid),common);scores=[];n=0;reason='missing_supported_features'
   for r in rr:s,keys,reason=score(aa,subset_vector(r.get(fid),common),fid);scores.append(s);n=len(keys)
   v=[np.mean([scores[i] for i,r in enumerate(refs) if r['target']==t]) for t in tg];mt,rk,iv=metrics(v,tg,q['target']);per.append(dict(query_id=q['id'],target=q['target'],query_source=q['source'],reference_source='lipogrid_2026',fingerprint_id=fid,setting='matched_sum_species_panel',n_input_lipids=len(kk),n_features=n,reason_code=reason,status='previouslyexaminedsource;development',**mt));rankrows.extend(dict(query_id=q['id'],query_target=q['target'],query_source=q['source'],reference_source='lipogrid_2026',fingerprint_id=fid,reference_target=t,similarity=v[i],rank=rk[i],inverse_rank=iv[i],n_features=n,reason_code=reason) for i,t in enumerate(tg))
 pd.DataFrame(per).to_csv(R/'tcell_proxy_development.csv',index=False);pd.DataFrame(rankrows).to_parquet(R/'tcell_proxy_complete_rankings.parquet',index=False)
if __name__=='__main__':run()

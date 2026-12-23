from common import *
from proxy import PIDS,extract_proxy,subset_vector
from reproducibility import compare_one,views
from profiles import contrast
import re

def load():
 oo=[];audit=[]
 for name,context in [('mmc3.xlsx','short7day_dualdose'),('mmc5.xlsx','long35day_weekly')]:
  p=D/('cers2_ASO_'+name);d=pd.read_excel(p,header=None);names=[re.sub(r'(?<=\d)-(?=\d+:\d+)', '_',re.sub(r';([1-9])',r';O\1',str(n))) for n in d.iloc[2:,3]];v=d.iloc[2:,4:].apply(pd.to_numeric,errors='coerce').to_numpy(float).T
  assert list(d.iloc[1,4:9].astype(str)) and v.shape[0]==10
  o=contrast('cers2_ASO_2021','cers2_ASO|'+context,'CERS2',names,v[5:],v[:5],d.iloc[1,9:].astype(str).tolist(),d.iloc[1,4:9].astype(str).tolist(),'mouse liver;GalNAc-ASO-1 vs saline;'+context);o.update(summary_only=False,ptype='ASO_KD',unit='pmol/ugprotein',quantification='molar_quantity',scientific_status='new_source_frozen_validation',redistribute_features=False)
  audit.append(dict(profile_id=o['id'],source_family_id=o['source'],target='CERS2',perturbation='GalNAc-ASO-1',context=context,n_treated=5,n_control=5,unit='pmol/ug protein',parent_lipids=len(o['parents']),molecular_lipids=len(o['mols']),Cer_Nacyl_molecules=sum(m['cls']=='Cer' for m in o['mol_meta'].values()),file_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),DOI='10.1016/j.ymthe.2021.08.021',cohort='two timecourse cohorts,one independent source family;not two sources'))
  oo.append(o)
 return oo,audit

def run():
 freeze();f=ROOT/'config/cers2_new_source_freeze.json';pins={'script':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'methods':hashlib.sha256((ROOT/'config/freeze.json').read_bytes()).hexdigest()}
 if f.exists():assert json.loads(f.read_text())['files']==pins
 else:f.write_text(json.dumps(dict(files=pins,status='beforeASOretrievaloutcomes;5mice/arm;explicit;Oconversiononly;HEKsinglemeasurementsnotpooled',utc=datetime.datetime.now(datetime.timezone.utc).isoformat()),indent=2))
 oo,audit=load();pd.DataFrame(audit).to_csv(R/'cers2_ASO_source_audit.csv',index=False);objects0=objects();grid=structural_grid(objects0);out=[];rankrows=[]
 for lib in ['spiegel_2022','lipogrid_2026']:
  refs=[r for r in objects0 if r['source']==lib];tg=sorted({r['target'] for r in refs});corep=set.intersection(*(set(r.get('summary',r['parents'])) for r in refs));corem=set.intersection(*(set(r['mols']) for r in refs))
  for q in oo:
   for setting in ['A_native_supported','B_matched_molecular']:
    molecular=setting.startswith('B');keys=sorted(set(q['mols'])&corem) if molecular else sorted(set(q['parents'])&corep);qo=fixed_panel(q,keys,molecular);rv=[fixed_panel(r,keys,molecular) for r in refs];qf=views(qo,grid);rf=[views(r,grid) for r in rv]
    for fid in IDS+PIDS:
     common=sorted(set.intersection(*(set(v[fid]['keys']) if fid in v else set() for v in rf)));a=qf.get(fid)
     if fid not in ['T3','T4']:a=subset_vector(a,common);rr=[subset_vector(v.get(fid),common) for v in rf]
     else:rr=[v.get(fid) for v in rf]
     s=[];n=0;reason='missing_required_measurement'
     for v in rr:sc,kk,reason=compare_one(a,v,fid);s.append(sc);n=len(kk)
     ss=[np.mean([s[i] for i,r in enumerate(refs) if r['target']==t]) for t in tg];mt,rk,iv=metrics(ss,tg,'CERS2');out.append(dict(profile_id=q['id'],target='CERS2',source_family_id=q['source'],reference_source=lib,fingerprint_id=fid,panel=setting,n_original_inputs=len(keys),n_features=n,reason_code=reason,validation_status='newASOmolar5mice/arm;fixedmethods;sourceheldout',**mt));rankrows.extend(dict(profile_id=q['id'],target='CERS2',reference_source=lib,reference_target=t,fingerprint_id=fid,panel=setting,similarity=ss[i],rank=rk[i],inverse_rank=iv[i],n_features=n,reason_code=reason) for i,t in enumerate(tg))
 pd.DataFrame(out).to_csv(R/'cers2_ASO_validation.csv',index=False);pd.DataFrame(rankrows).to_parquet(R/'cers2_ASO_complete_rankings.parquet',index=False)
 # Mechanistic pool transfer only: one positive label, no classification claim.
 glia=next(o for o in objects0 if o['source']=='glia_cers2_2023');trans=[]
 for q in oo:
  keys=sorted({k for k,m in q['mol_meta'].items() if m['cls']=='Cer'}&{k for k,m in glia['mol_meta'].items() if m['cls']=='Cer'});a=extract(restricted(q,keys));b=extract(restricted(glia,keys))
  for fid in ['S2','F1','F2','A1','A2','A4','A5']:
   s,kk,reason=compare_one(a.get(fid),b.get(fid),fid);trans.append(dict(query_id=q['id'],reference_id=glia['id'],fingerprint_id=fid,n_Cer_inputs=len(keys),n_features=len(kk),similarity=s,reason_code=reason,interpretation='Cer-only pool;one target;no gene specificity or accuracy claim'))
 pd.DataFrame(trans).to_csv(R/'cers2_ASO_Nacyl_transfer.csv',index=False)
 print(pd.DataFrame(out).query('reference_source=="lipogrid_2026" and panel=="A_native_supported"')[['profile_id','fingerprint_id','same_similarity','correct_rank','score_margin']].to_string(index=False))
if __name__=='__main__':run()

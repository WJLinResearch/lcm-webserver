"""New FADS2 targeted panels: species-normalized values do NOT support pooled quantities."""
from common import *
from proxy import extract_proxy,PIDS,subset_vector,score
from reproducibility import compare_one
from profiles import contrast

def load_targeted():
 p=D/'fads2_testis_source.xlsx';d=pd.read_excel(p,'Fig2',header=None);e=pd.read_excel(p,'Fig4',header=None);out=[];audit=[]
 specs=[('Liver',d,[(range(2,14),1,list(range(2,5)),list(range(5,8))),(range(2,14),9,list(range(10,13)),list(range(13,16)))]),('Testis',d,[(range(19,31),1,list(range(2,6)),list(range(6,10))),(range(19,31),11,list(range(12,16)),list(range(16,20)))]),('Leydig',e,[(range(2,11),1,list(range(2,5)),list(range(5,8))),(range(2,11),9,list(range(10,13)),list(range(13,16)))])]
 import re
 for tissue,df,blocks in specs:
  names=[];qc=[];cc=[]
  for rows,col,ci,qi in blocks:
   for i in rows:
    if i>=len(df):continue
    name=str(df.iloc[i,col]).strip()
    if not name.startswith(('PC ','PE ')):continue
    clean=re.sub(r'n-\d+','',name);names.append(clean);qc.append(pd.to_numeric(df.iloc[i,qi],errors='coerce').to_numpy(float));cc.append(pd.to_numeric(df.iloc[i,ci],errors='coerce').to_numpy(float))
  assert len(names)==(18 if tissue=='Leydig' else 24),'Source row coverage mismatch'
  q=np.array(qc).T;c=np.array(cc).T;o=contrast('fads2_ley dig_2022'.replace(' ',''),'fads2_2022|'+tissue,'FADS2',names,q,c,list(range(len(q))),list(range(len(c))),tissue+';WT-normalized per species;targeted HUFA graph panel');o.update(summary_only=False,ptype='KO',unit='percent of species-specific WT mean',quantification='species_specific_normalization;no pooled quantities',scientific_status='new_source_frozen_validation',redistribute_features=False)
  # Multiple molecules mapping to one sum key cannot be quantitatively pooled in these units.
  from collections import Counter
  count=Counter(a['key'] for a in o['mol_meta'].values());o['parents']={k:v for k,v in o['parents'].items() if count[k]==1}
  audit.append(dict(profile_id=o['id'],source=o['source'],target='FADS2',context=tissue,original_lipids=len(names),complete_positive_molecules=len(o['mols']),unique_supported_sum_keys=len(o['parents']),n_KO=len(q),n_control=len(c),allzero_or_nonpositive_removed=int((~(np.r_[q,c]>0).all(axis=0)).sum()),sample_unit='mice for liver/testis;primary Leydig cells;individual linkage to mouse IDs unavailable',quantification=o['quantification'],eligibility='species_response_only;C/F/A/D quantitative pooling ineligible',panel_bias='author-selected HUFA-containing PC/PE;not full tested lipidome',file_sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
  out.append(o)
 return out,audit

def run():
 freeze();path=ROOT/'config/new_source_parser_freeze.json';pins={'script':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'methods':hashlib.sha256((ROOT/'config/freeze.json').read_bytes()).hexdigest()}
 if path.exists():assert json.loads(path.read_text())['files']==pins
 else:path.write_text(json.dumps(dict(files=pins,status='schema and normalization audited before retrieval outcomes;no new thresholds',utc=datetime.datetime.now(datetime.timezone.utc).isoformat()),indent=2))
 oo,audit=load_targeted();pd.DataFrame(audit).to_csv(R/'new_source_measurement_audit.csv',index=False);refsall=objects();grid=structural_grid(refsall);out=[];allr=[]
 for lib in ['spiegel_2022','lipogrid_2026']:
  refs=[r for r in refsall if r['source']==lib];targets=sorted({r['target'] for r in refs});corep=set.intersection(*(set(r.get('summary',r['parents'])) for r in refs));corem=set.intersection(*(set(r['mols']) for r in refs))
  for o in oo:
   for panel,molecular in [('supported_sum_inputs',False),('matched_molecular_inputs',True)]:
    keys=sorted(set(o['mols'])&corem) if molecular else sorted(set(o['parents'])&corep)
    q=fixed_panel(o,keys,molecular);rr=[fixed_panel(r,keys,molecular) for r in refs];qf=extract(q,grid);qf={k:v for k,v in qf.items() if k[0] in ['S','T']};qf.update(extract_proxy(q));rf=[]
    for r in rr:
     # Same summary-derived representation is used on both sides, not unlike class pool constituents.
     v=extract(r,grid);v.update(extract_proxy(r));rf.append(v)
    for fid in IDS+PIDS:
     aa=qf.get(fid);common=sorted(set.intersection(*(set(v[fid]['keys']) if fid in v else set() for v in rf)))
     if fid not in ['T3','T4']:
      aa=subset_vector(aa,common);b=[subset_vector(v.get(fid),common) for v in rf]
     else:b=[v.get(fid) for v in rf]
     vals=[];n=0;reason='missing_required_measurement'
     for v in b:s,kk,reason=compare_one(aa,v,fid);vals.append(s);n=len(kk)
     ss=[np.mean([vals[i] for i,r in enumerate(refs) if r['target']==t]) for t in targets];mt,rk,iv=metrics(ss,targets,'FADS2');out.append(dict(profile_id=o['id'],target='FADS2',source_family_id=o['source'],reference_source=lib,fingerprint_id=fid,panel=panel,n_original_inputs=len(keys),n_features=n,reason_code=reason,validation_status='new independent targeted source;fixed methods;species-specific normalization excludes pools',**mt))
     allr.extend(dict(profile_id=o['id'],target='FADS2',reference_source=lib,reference_target=t,fingerprint_id=fid,panel=panel,similarity=ss[i],rank=rk[i],inverse_rank=iv[i],n_features=n,reason_code=reason) for i,t in enumerate(targets))
 pd.DataFrame(out).to_csv(R/'independent_reference_validation.csv',index=False);pd.DataFrame(allr).to_parquet(R/'independent_complete_rankings.parquet',index=False)
 print(pd.DataFrame(out).query('reference_source=="lipogrid_2026" and panel=="supported_sum_inputs"')[['profile_id','fingerprint_id','n_original_inputs','n_features','same_similarity','correct_rank','reason_code']].to_string(index=False))
if __name__=='__main__':run()

#!/usr/bin/env python3
"""Prepare retrospective NSC numerical examples; never label them new validation."""
from pathlib import Path
import argparse,json,hashlib,sys
R=Path(__file__).resolve().parent;sys.path.insert(0,str(R/'vendor/comprehensive_benchmark_20261203/scripts'))
from cb_common import pd,np
from profiles import contrast
from profile_io import save

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--workbook',required=True);p.add_argument('--metadata',default=str(R/'provenance/neural_sample_metadata.csv'));p.add_argument('--output',required=True);p.add_argument('--library-output');a=p.parse_args();out=Path(a.output);out.mkdir(parents=True,exist_ok=True);df=pd.read_excel(a.workbook,sheet_name='Invitro#2.all.lipid_conc');meta=pd.read_csv(a.metadata).set_index('local_sample_id').loc[df.columns[1:]];names=df.LipidIon.tolist();mat=df.iloc[:,1:].to_numpy(float).T;manifest=[];objects=[]
 for age in meta.age.unique():
  for target in ['Agpat3','Elovl5','Fads2','Mboat2','Pla2g4e']:
   q=meta.condition.eq(target+' KO')&meta.age.eq(age);c=meta.condition.eq('Control')&meta.age.eq(age);qn=[s.split('_')[0] for s in meta.index[q]];cn=[s.split('_')[0] for s in meta.index[c]];assert qn==cn and len(qn)==4;sid='neural|'+target.upper()+'|'+age.split()[0];o=contrast('neural_nsc_2026',sid,target.upper(),names,mat[q],mat[c],qn,cn,'mouse NSC;'+age,True);o.update(ptype='KO',unit='author median normalized mixedclass calibration',quantification='relative_intensity_proxy',summary_only=False);objects.append(o)
   cols=['T'+str(i+1) for i in range(q.sum())]+['C'+str(i+1) for i in range(c.sum())];x=pd.DataFrame(np.r_[mat[q],mat[c]].T,columns=cols);x.insert(0,'lipid',names);file=sid.replace('|','__')+'_samples.csv';x.to_csv(out/file,index=False)
   manifest.append(dict(query_id=sid,target='10090|'+target.upper(),source='neural_nsc_2026',file=file,mode='samples',controls='C1,C2,C3,C4',treatments='T1,T2,T3,T4',quantification='relative_intensity_proxy',role='previously inspected development demonstration;not independent validation',paired_donors=','.join(qn)))
 pd.DataFrame(manifest).to_csv(out/'manifest.csv',index=False);save(out/'prepared_profiles.json.gz',objects);print(json.dumps(dict(examples=len(manifest),actual_raw_source=True,new_validation=False,source_sha256=hashlib.sha256(Path(a.workbook).read_bytes()).hexdigest()),indent=2))
 if a.library_output:
  frozen=pd.read_csv(R/'provenance/frozen_profile_metadata.csv',keep_default_na=False).set_index('profile_id');pr=pd.read_csv(R/'provenance/profile_qualification.csv').set_index('profile_id');fp=pd.read_csv(R/'provenance/fingerprint_qualification.csv').set_index(['profile_id','fingerprint_id']);records=[]
  for o in objects:
   sid=o['id'];row=frozen.loc[sid].to_dict();q=pr.loc[sid];g=fp.loc[sid];masks={'Full':g.index.tolist()}
   for policy in ['Extended','Core']:masks[policy]=[f for f,x in g.iterrows() if bool(x.measurement_eligible) and x.tier in (['A'] if policy=='Core' else ['A','B'])]
   records.append(dict(id=sid,target=row['strict_genetic_target'],source=o['source'],genetic_reference=True,profile=o,metadata=row,admission=dict(Full=True,Extended=bool(q.extended_qualified),Core=bool(q.core_qualified)),fingerprints=masks))
  save(a.library_output,dict(schema='LCM numerical profile library 1',scope='10 frozen NSC references;five mouse targets;one source;licensed demonstrator subset,not the complete Extended atlas',records=records))
if __name__=='__main__':main()

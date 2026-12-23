from pathlib import Path
import sys,json,re,zipfile
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1];PROJECT=ROOT.parent
sys.path.insert(0,str(PROJECT/'reaction_fingerprint_20261130/multilevel/scripts'))
from analyze import load,contrast,annotate
from core import properties

QUANT={'spiegel_2022':('mol%','molar_composition'),'neural_nsc_2026':('author median normalized mixedclass calibration','relative_intensity_proxy'),'glia_cers2_2023':('pmol/mgprotein','molar_quantity'),'elovl6_pancreas_2025':('nmol/mgDNA','molar_quantity'),'cers2_18tissues_2025':('pmol/mgdrytissue','molar_quantity'),'cabukusta_ltp_2024':('fixedpanelnormalizedintensity','relative_intensity_proxy'),'il10_cers2_bmdm_2024':('unresolved directinfusion','conditional_control_conflict'),'lipogrid_2026':('TIC+runadjustment+1pseudocount','summary_transformed_response')}

def all_profiles():
 refs,queries=load();objs=refs+queries
 for o in objs:o['ptype']='KO'
 ds=pd.DataFrame(json.loads((PROJECT/'data/metadata/elovl6_data.json').read_text()).values());a=pd.DataFrame(json.loads((PROJECT/'data/metadata/elovl6_factors.json').read_text()).values()).set_index('local_sample_id');mat=pd.DataFrame({r.metabolite_name:r.DATA for _,r in ds.iterrows()}).apply(pd.to_numeric,errors='coerce');a=a.loc[mat.index]
 for t,c,target,pt in [('shELOVL6_1','shControl','ELOVL6','KD'),('shELOVL6_3','shControl','ELOVL6','KD'),('ELOVL inhibitor','vehicle control','ELOVL_inhibitor_unspecified','drug')]:
  qi=a.factors.eq('Treatment:'+t);ci=a.factors.eq('Treatment:'+c);o=contrast('elovl6_pancreas_2025','elovl6|'+t,target,list(mat.columns),mat.loc[qi].to_numpy(),mat.loc[ci].to_numpy(),list(a.index[qi]),list(a.index[ci]),'T3M4;'+t+' vs '+c);o['ptype']=pt;objs.append(o)
 # Existing independent 18tissue resource; tissues are one sourcefamily.
 path=PROJECT/'phase2/data/metadata/CerS2_sphingolipids_concentrations_pmol_mg.xlsx'
 if path.exists():
  wb=pd.ExcelFile(path)
  for tissue in wb.sheet_names:
   d=pd.read_excel(wb,tissue);d=d[d.iloc[:,0].notna()];lab=d.iloc[:,0].astype(str).str.strip();names=[re.sub(r'^SM \d+:\d+ ([dmt]\d+:\d+/\d+:\d+)$',r'SM \1',str(n)) for n in d.columns[2:]];v=d.iloc[:,2:].apply(pd.to_numeric,errors='coerce').to_numpy(float);q=lab.eq('-/-');c=lab.eq('+/+');o=contrast('cers2_18tissues_2025','cers2_tissue|'+tissue,'CERS2',names,v[q],v[c],list(d.index[q]),list(d.index[c]),'mouse '+tissue);o['ptype']='KO';objs.append(o)
 # Previously verified two controlled batches; source fixed blank-qualified panel.
 z=zipfile.ZipFile(PROJECT/'data/metadata/isoda_LTP_KO.zip');a=pd.read_csv(z.open('sample_annotations.csv')).set_index('ID');d=pd.read_csv(z.open('measurement_data.csv')).set_index('ID');sel=a[(a.Sample_type=='Sample')&a.Batch.isin([1,2])];mapping=pd.read_csv(PROJECT/'results/tables/isoda_mapping_audit.csv');names=mapping[mapping.in_fixed_panel].original_name.tolist();values=d[names].div(d[names].sum(axis=1),axis=0)
 for gene,g in sel[sel.LTP_Family!='Non_target'].groupby('Target.Gene.Symbol'):
  if g.Batch.nunique()!=2:continue
  qi=g.index;ci=sel[sel.LTP_Family=='Non_target'].index;o=contrast('cabukusta_ltp_2024','isoda|'+gene,gene,names,values.loc[qi].to_numpy(),values.loc[ci].to_numpy(),list(qi),list(ci),'MelJuSo; controlledbatch1/2');o['batch_q']=sel.loc[qi].Batch.tolist();o['batch_c']=sel.loc[ci].Batch.tolist();o['ptype']='KO';objs.append(o)
 # Use summary for profiles not reconstructed above, preserving original effects.
 f=pd.read_parquet(PROJECT/'phase2/registry/fingerprints.parquet');known={o['id'] for o in objs}
 for sid,g in f.groupby('signature_id'):
  if sid in known:continue
  src=g.source_family_id.iloc[0];objs.append(dict(id=sid,source=src,target=g.target.iloc[0],parents={},mols={},mol_meta={},nq=None,nc=None,qn=[],cn=[],paired=False,context='source summary;see existing registry',summary=g.set_index('lipid').effect.to_dict(),summary_scale=g.effect_scale.iloc[0],ptype='KO',mapping=[]))
 assert len({o['id'] for o in objs})==len(objs)
 for o in objs:
  o['unit'],o['quantification']=QUANT[o['source']];o['summary_only']='summary' in o;o['scientific_status']='conditional_hold' if o['source']=='il10_cers2_bmdm_2024' else 'eligible_development';o['redistribute_features']=o['source'] not in ['glia_cers2_2023','elovl6_pancreas_2025','cabukusta_ltp_2024']
 return objs

def estimate(z,o):
 q=z[:o['nq']];c=z[o['nq']:]
 if 'batch_q' in o:
  vals=[]
  for batch in [1,2]:vals.append(q[np.array(o['batch_q'])==batch].mean(axis=0)-c[np.array(o['batch_c'])==batch].mean(axis=0))
  v=np.array(vals);return v.mean(axis=0),v.std(axis=0,ddof=1)/np.sqrt(2)
 e=q.mean(axis=0)-c.mean(axis=0)
 if o['paired']:
  assert o['qn']==o['cn'];s=(q-c).std(axis=0,ddof=1)/np.sqrt(len(q))
 else:s=np.sqrt(q.var(axis=0,ddof=1)/len(q)+c.var(axis=0,ddof=1)/len(c))
 return e,s

def restricted(o,keys,degrade=False):
 out=dict(o);out['mols']={k:o['mols'][k] for k in keys};out['mol_meta']={k:o['mol_meta'][k] for k in keys};p={}
 for k in keys:
  key=o['mol_meta'][k]['key'];p[key]=p.get(key,0)+o['mols'][k]
 out['parents']=p
 if degrade:out['mols']={};out['mol_meta']={}
 return out

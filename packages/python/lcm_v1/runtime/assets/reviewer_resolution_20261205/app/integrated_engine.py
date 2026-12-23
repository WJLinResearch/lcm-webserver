"""One input-to-evidence workflow using frozen inference and explicit estimands.
No learned weights, target-conditioned feature selection or probability scores.
"""
from pathlib import Path
import sys,json,pickle,hashlib,copy,io,zipfile
import numpy as np,pandas as pd
from scipy.stats import rankdata
ROOT=Path(__file__).resolve().parents[1];P=ROOT.parent
SC=P/'atlas_reconstruction_20261204/workflow/frozen_scoring';sys.path.insert(0,str(SC))
from lcm_score import FrozenSearch,parse_input,FullAdapter,FIDS,VIEWS,safe_cos
from cb_common import lcm
from profile_io import load,save
from profiles import annotate
sys.path.insert(0,str(P/'biological_framework_20261205/scripts'))
from integrated_policy import pair_policy,estimand,route_scores
sys.path.insert(0,str(P/'biological_validation_20261205/scripts'))
from biochemical_views import views,effect,pool_ok,STRUCT,cls,good
from control_background import assess as assess_control_background
from within_class_views import views
from carrier_evidence import values as carrier_values,paired as carrier_pairs

BIO_PATH=P/'biological_validation_20261205/tables/profile_biological_evidence_registry.csv'
if (ROOT/'tables/gene_by_source_biological_registry.csv').exists():BIO_PATH=ROOT/'tables/gene_by_source_biological_registry.csv'
GENE_PATH=P/'biological_validation_20261205/tables/gene_biological_expectations.csv'
SELECT=['S1','S2','C1','C2','C3','S4','S5','S6','A1','A4','A5','A6','F5','F6','T1','P_Cmean']

def frame(rows):return pd.DataFrame(rows)
def clean(x):
 if isinstance(x,pd.DataFrame):return json.loads(x.to_json(orient='records',force_ascii=False))
 return x

def read_csv_input(content):
 import csv
 text=content.decode('utf-8-sig') if isinstance(content,bytes) else content
 header=next(csv.reader(io.StringIO(text)),[]);header=[x.strip() for x in header]
 if len(header)!=len(set(header)):raise ValueError('Duplicate column names in original CSV header')
 return pd.read_csv(io.StringIO(text))

def export_result(result,directory):
 directory=Path(directory);directory.mkdir(parents=True,exist_ok=True)
 for name,df in result['tables'].items():df.to_csv(directory/(name+'.csv'),index=False)
 (directory/'audit.json').write_text(json.dumps(result['audit'],indent=2,ensure_ascii=False,default=str))
 return directory

def result_zip(result):
 b=io.BytesIO()
 with zipfile.ZipFile(b,'w',zipfile.ZIP_DEFLATED) as z:
  for name,df in result['tables'].items():z.writestr(name+'.csv',df.to_csv(index=False))
  z.writestr('audit.json',json.dumps(result['audit'],indent=2,ensure_ascii=False,default=str))
 return b.getvalue()

def parse_uploaded(df,opts):
 df=df.copy();df.columns=[str(c).strip() for c in df];mode=opts.get('mode','log2FC');mode='samples' if mode=='matrix' else mode
 if mode not in ['log2FC','quantities','samples']:raise ValueError('Unsupported input mode')
 if len(df)==0 or len(df)>10000:raise ValueError('Input must contain1–10000 lipid rows')
 if len(set(df.columns))!=len(df.columns):raise ValueError('Duplicate column names')
 lc=next((c for c in df if c.lower() in ['lipid','lipid_name']),None)
 if not lc:raise ValueError('lipid column required')
 controls=opts.get('controls') or [];treated=opts.get('treatments') or []
 if isinstance(controls,str):controls=[s.strip() for s in controls.split(',') if s.strip()]
 if isinstance(treated,str):treated=[s.strip() for s in treated.split(',') if s.strip()]
 if mode=='quantities':controls=['control'];treated=['treatment']
 if mode!='log2FC':
  if not controls or not treated:raise ValueError('Specify nonempty control and treatment sample groups')
  if len(set(controls))!=len(controls) or len(set(treated))!=len(treated):raise ValueError('A sample cannot be duplicated within a group')
  if set(controls)&set(treated):raise ValueError('Control and treatment groups overlap')
  if any(c not in df for c in controls+treated):raise ValueError('Specified sample column is missing')
  if opts.get('paired'):raise ValueError('Arbitrary paired/repeated-measures uploads are unsupported; supply a correctly estimated summary instead')
 else:
  fc=next((c for c in df if c.lower()=='log2fc'),None)
  if not fc:raise ValueError('log2FC column required')
  controls=[];treated=[]
 mapping=[];groups={};valid_rows=[]
 for i,row in df.iterrows():
  name=str(row[lc]).strip();a=annotate(name);reason='';values=pd.to_numeric(row[controls+treated] if mode!='log2FC' else pd.Series([row[fc]]),errors='coerce').to_numpy(float)
  if a is None:reason='Unrecognized or ambiguous lipid identity'
  elif not np.isfinite(values).all():reason='Missing/non-numeric/non-finite response or quantity; excluded without imputation'
  elif mode!='log2FC' and not (values>0).all():reason='Nonpositive quantity; excluded without pseudocount'
  if not reason:
   groups.setdefault(a['key'],[]).append(a.get('mol'));valid_rows.append(i)
  mapping.append(dict(input_row=int(i)+2,original=name,parent=a['key'] if a else None,molecular=a.get('mol') if a else None,structural_resolution=a.get('resolution') if a else 'unresolved',explicit_acyl_chains=str(a['acyl']) if a else '[]',status='retained' if not reason else 'excluded',reason=reason or 'supported original identity; no inferred positions or unmeasured acyl chains'))
 for key,vals in groups.items():
  if len(vals)>1:
   if mode=='log2FC':raise ValueError('Multiple rows map to '+key+': summary fold changes cannot reconstruct a parent pool')
   if any(v in ['',None] for v in vals) or len(set(vals))!=len(vals):raise ValueError('Duplicate or overlapping parent/molecular measurement pool: '+key)
   if opts.get('quantification','relative_intensity_proxy') not in ['molar_quantity','molar_composition','species_specific_normalization:verified_class_molar_fraction']:raise ValueError('Parent reconstruction requires additive molar quantities/fractions; independently scaled intensity channels cannot be pooled automatically: '+key)
 if not valid_rows:raise ValueError('No valid recognized lipid quantities/responses remain')
 q=parse_input(df.loc[valid_rows].reset_index(drop=True),mode,controls,treated,opts.get('quantification','relative_intensity_proxy'))
 quant=opts.get('quantification','relative_intensity_proxy');den=opts.get('denominator','unknown')
 units={'protein':'pmol/mgprotein','DNA':'nmol/mgDNA','dry_tissue_mass':'pmol/mgdrytissue','wet_tissue_mass':'umol/gwettissue'}
 if mode!='log2FC':q['unit']=units.get(den,'unknown denominator') if quant=='molar_quantity' else 'mol%' if quant=='molar_composition' else opts.get('unit','normalized relative intensity')
 if quant=='relative_intensity_proxy' and den in ['sample_total','sample_median']:q['documented_scalar_normalization']=den
 if mode=='log2FC' and opts.get('summary_estimand')=='mean_log_difference':q.update(declared_summary_estimand='mean_log_difference',declared_original_quantification=quant,declared_original_unit=units.get(den,'mol%' if quant=='molar_composition' else 'unknown'))
 q['source']={'sun_cers2_brain_2026':'cers2_brain_sun_2026'}.get(opts.get('query_source','uploaded'),opts.get('query_source','uploaded'));q['id']=opts.get('query_id','uploaded');q['input_audit']=dict(input_rows=len(df),retained_rows=len(valid_rows),excluded_rows=len(df)-len(valid_rows),mode=mode,control_samples=controls,treatment_samples=treated,biological_variability_estimable=mode=='samples' and min(len(controls),len(treated))>=2,replicate_note='One versus one permits a response, not biological variance estimation' if mode=='quantities' else 'Unpaired sample groups; biological independence is user-declared, not inferred from columns',quantification=quant,denominator=den,no_imputation=True)
 return q,frame(mapping)

def local_records():
 O=pickle.load(open(P/'quality_first_v13_20261203/data/frozen_atlas_v13_profiles.pkl','rb'));A=pd.read_csv(P/'quality_first_v13_20261203/results/frozen_atlas_v13.csv',keep_default_na=False,dtype={'taxid':str});Q=pd.read_csv(P/'quality_first_v13_20261203/results/active_profile_quality_registry.csv').set_index('profile_id');F=pd.read_csv(P/'quality_first_v13_20261203/results/active_fingerprint_quality_registry.csv').set_index(['profile_id','fingerprint_id']);out=[]
 for o,a in zip(O,A.itertuples()):
  pid=o['id'];experimental=bool(a.eligible_for_experimental_reference);genetic=bool(a.strict_genetic_target) and experimental;layer='genetic' if genetic else 'drug' if a.perturbation_type=='drug' and experimental else 'disease' if a.eligible_for_exploratory_disease_layer else 'held'
  admission={k:bool(experimental and (True if k=='Full' else Q.loc[pid,'extended_qualified' if k=='Extended' else 'core_qualified'])) for k in ['Full','Extended','Core']};allowed={}
  for policy in admission:
   allowed[policy]=[f for f in FIDS if policy=='Full' or (pid,f) in F.index and bool(F.loc[(pid,f),'measurement_eligible']) and F.loc[(pid,f),'tier'] in (['A','B'] if policy=='Extended' else ['A'])]
  out.append(dict(id=pid,source=o['source'],target=a.strict_genetic_target if genetic else pid,profile=o,genetic_reference=genetic,layer=layer,admission=admission,fingerprints=allowed,metadata=dict(DOI=a.source_DOI,context=a.context,taxid=a.taxid,tier=Q.loc[pid,'tier'] if pid in Q.index else 'not qualified',publication_status='preprint' if o['source']=='lipogrid_2026' else 'repository-only/uncertain' if o['source']=='tofa_huh7_2019' else 'journal source;see provenance',eligible_for_experimental_reference=experimental)))
 return out

def molecular_match_audit(q,ref,pid):
 qmp={};rmp={}
 for o,mp in [(q,qmp),(ref,rmp)]:
  for k,a in o.get('mol_meta',{}).items():mp.setdefault(a['key'],set()).add(k)
 qs=set(q.get('summary',q.get('parents',{})));rs=set(ref.get('summary',ref.get('parents',{})));rows=[]
 for key in sorted(qs&rs):
  a=qmp.get(key,set());b=rmp.get(key,set());exact=a&b
  cat='incomplete_parent_pool' if a and b and a!=b else 'reconstructed_parent_pool' if bool(a)!=bool(b) else 'sum_composition_match' if not a and not b else 'reconstructed_parent_pool'
  rows.append(dict(reference_id=pid,parent=key,comparison_type=cat,exact_molecular_matches=len(exact),query_explicit_constituents=';'.join(sorted(a)),reference_explicit_constituents=';'.join(sorted(b)),physical_pool_completeness='unknown;identical parent names do not prove identical isomer coverage',interpretation='Exact molecular coordinates compared separately by S2; sum match never establishes sn or double-bond positions'))
 return rows

def aggregate_signed(prof,score,route):
 g=prof.groupby(['reference_target','source'])[score].mean().groupby('reference_target').mean();ok=g.notna();r=pd.Series(np.nan,index=g.index);r[ok]=rankdata(-g[ok]);neg=ok&(g<0);inv=pd.Series(np.nan,index=g.index)
 if neg.any():inv[neg]=rankdata(g[neg]);out=[]
 else:out=[]
 for t,x in g.items():out.append(dict(target=t,score=x,rank=r[t],inverse_rank=inv[t],route=route,scorable=bool(np.isfinite(x)),positive_evidence=bool(x>0),inverse_evidence=bool(x<0),source_count=prof[(prof.reference_target==t)&prof[score].notna()].source.nunique()))
 return frame(out)

class IntegratedLCM:
 def __init__(self,records=None):
  self.full_available=records is None
  self.records=records if records is not None else local_records();self.bio=pd.read_csv(BIO_PATH).set_index('profile_id') if BIO_PATH.exists() else pd.DataFrame();self.functions=pd.read_csv(GENE_PATH).drop_duplicates('gene').set_index('gene') if GENE_PATH.exists() else pd.DataFrame()
  release_meta=pd.read_csv(ROOT/'tables/release_reference_metadata.csv',keep_default_na=False,dtype={'taxid':str}).set_index('profile_id') if (ROOT/'tables/release_reference_metadata.csv').exists() else pd.DataFrame()
  for r in self.records:
   if 'layer' not in r:r['layer']='genetic' if r['genetic_reference'] else 'drug'
   if 'metadata' not in r:r['metadata']=dict(DOI='see source manifest',context=r['profile'].get('context',''),taxid=str(r['target']).split('|')[0],tier='A/B;see qualification registry',publication_status='preprint' if r['source']=='lipogrid_2026' else 'repository-only/uncertain' if r['source']=='tofa_huh7_2019' else 'journal source;see provenance')
   if records is not None and r['id'] in release_meta.index:r['metadata']={k:v for k,v in release_meta.loc[r['id']].to_dict().items() if k not in ['target','source','layer']}
 def analyze(self,q,opts,mapping=None):
  layer=opts.get('reference_layer','genetic');subset=opts.get('subset','Extended');policy='Core' if subset=='Replication-supported' else 'Extended' if subset=='Peer-reviewed' else subset
  if policy not in ['Full','Extended','Core']:raise ValueError('Unknown reference subset')
  if policy=='Full' and not self.full_available:raise ValueError('Full Atlas is not supplied by the Extended-only reconstruction; use Extended/Core or a separately verified full local atlas')
  chosen=[r for r in self.records if r['layer']==layer and (layer=='disease' or r['admission'].get(policy,False)) and r['source']!=q['source'] and (subset!='Peer-reviewed' or r['metadata']['publication_status'].startswith('journal')) and (not opts.get('taxid') or r['metadata']['taxid']==str(opts['taxid'])) and (not opts.get('sources') or r['source'] in opts['sources'])]
  if not chosen:raise ValueError('No references under this layer/source/quality selection')
  # FrozenSearch is reused verbatim for every layer; non-genetic profiles are
  # temporarily generic retrieval candidates, retaining profile identities.
  search_records=[]
  for r in chosen:
   rr=dict(r,genetic_reference=True);rr['admission']=dict(r['admission']);rr['fingerprints']=copy.deepcopy(r['fingerprints'])
   if layer=='disease':rr['admission'][policy]=True;rr['fingerprints'][policy]=list(FIDS)
   search_records.append(rr)
  raw=FrozenSearch(search_records).score(q,[q['source']],policy)
  compat=route_scores(raw,q,search_records)
  # One raw Species global ranking remains the frozen original-response route.
  rankings=raw['rankings'].rename(columns={'reference_target':'target'});global_rank=rankings[rankings.method.eq('Species')].copy();global_rank['route']='original_response_exploratory_if_incompatible'
  prof=raw['profiles'].rename(columns={'Species':'species_similarity'});md={r['id']:r['metadata'] for r in chosen};prof['tier']=prof.reference_id.map(lambda p:md[p]['tier']);prof['DOI']=prof.reference_id.map(lambda p:md[p]['DOI']);prof['context']=prof.reference_id.map(lambda p:md[p]['context'])
  pf=raw['paired_features'].copy();ann=[];bio=[];byid={r['id']:r for r in chosen}
  if len(pf):
   pf=pf.merge(prof[['reference_id','reference_target','source']],on='reference_id',how='left')
   den=pf.groupby('reference_id').apply(lambda z:float(np.linalg.norm(z.query_log2FC)*np.linalg.norm(z.reference_log2FC)),include_groups=False)
   pf['cosine_contribution']=pf['product']/pf.reference_id.map(den).replace(0,np.nan)
   pf['evidence']='descriptive signed lipid contribution;not target probability or flux'
  for row in prof.itertuples():
   ref=byid[row.reference_id]['profile'];ann.extend(molecular_match_audit(q,ref,row.reference_id));g=ref.get('target','');b=self.bio.loc[row.reference_id].to_dict() if row.reference_id in self.bio.index else {};func=self.functions.loc[g].to_dict() if g in self.functions.index else {};bio.append(dict(reference_id=row.reference_id,target=row.reference_target,source=row.source,tier=row.tier,function=func.get('function','not curated'),biological_concordance=b.get('biological_concordance','not adjudicated'),biological_limit=b.get('reason','No gene-specific biological adjudication; similarity does not validate mechanism'),function_source=func.get('function_source',''),source_DOI=row.DOI))
  # On-demand four-view reconstruction with identical pairwise quantities.
  parent_views=views(q);view_rows=[dict(view=v,lipid=k,response=e) for v,d in parent_views.items() for k,e in d.items()];four=[];view_support=[]
  for r in chosen:
   ref=r['profile'];qs=set(q.get('summary',q['parents']));rs=set(ref.get('summary',ref['parents']));shared=qs&rs;v1=views(q,shared);v2=views(ref,shared)
   for v in 'BCD':
    common=sorted(set(v1.get(v,{}))&set(v2.get(v,{})));a=np.array([v1[v][k] for k in common]);b=np.array([v2[v][k] for k in common]);score=safe_cos(a,b) if len(a)>=15 else np.nan
    # Original S1 qualification is necessary for parent-species compositions.
    if 'S1' not in r['fingerprints'].get(policy,[]) and layer!='disease':score=np.nan
    four.append(dict(reference_id=r['id'],reference_target=r['target'],source=r['source'],view=v,score=score,shared_lipids=len(common),status='valid common molar-pool comparison' if len(common)>=15 else 'NA: quantitative or measurement support unavailable'))
  four=frame(four);composition_rankings=pd.concat([aggregate_signed(four[four.view.eq(v)],'score',v) for v in 'BCD'],ignore_index=True)
  requested=opts.get('view','A');route=opts.get('route','original_exploratory')
  if requested!='A' and not parent_views.get(requested):raise ValueError('Requested composition is unavailable for this input; summary-only or incompatible intensity cannot reconstruct a molar pool')
  active=global_rank if requested=='A' else composition_rankings[composition_rankings.route.eq(requested)].copy()
  if requested=='A' and route!='original_exploratory':
   if route not in ['compatible_abundance','relative_remodeling']:raise ValueError('Unknown comparison route')
   active=compat['compatible_rankings'].query('route==@route').rename(columns={'reference_target':'target'}).copy()
  active=active.sort_values(['rank','target'],na_position='last');positive=active[active.score.gt(0)&active.scorable].copy();inverse=active[active.score.lt(0)&active.scorable].sort_values(['inverse_rank','target']).copy()
  # Explanation tables retain all profiles, measured support and uncertainty.
  evidence=raw['fingerprints'].rename(columns={'fingerprint':'fingerprint_id','score':'similarity','reference_target':'target'});evidence['score_meaning']='fingerprint cosine;not an activity estimate'
  structural=[];struct_features=[];ad=FullAdapter([q]+[r['profile'] for r in chosen])
  for j,r in enumerate(chosen,1):
   qp,rp,qm,rm,aq,ar,info=ad.inputs(0,j)
   for f in SELECT:
    aa,bb=(qp,rp) if f.startswith('P_') or f[0]=='C' or f in ['S6','T1'] else (aq,ar) if f[0]=='A' else (qm,rm) if f[0] in 'FD' or f=='S2' else (ad.natives[0],ad.natives[j])
    x,y=aa.get(f),bb.get(f);v=lcm.dot_score(x,y,f);eligible=f in r['fingerprints'].get(policy,[]) or layer=='disease'
    structural.append(dict(reference_id=r['id'],reference_target=r['target'],source=r['source'],fingerprint=f,similarity=v[0] if eligible else np.nan,shared_features=v[1],query_coverage=v[2],reference_coverage=v[3],status=v[4] if eligible else 'quality mask',abundance_compatible=info['abundance_compatible'],molar_pools_compatible=info['molar_pools_compatible'],interpretation='Structural evidence only; no new overall score; explicit-chain quantities required for acyl pools'))
    if x and y:
     xi=dict(zip(x['keys'],x['e']));yi=dict(zip(y['keys'],y['e']))
     struct_features.extend(dict(reference_id=r['id'],fingerprint=f,feature=k,query_response=xi[k],reference_response=yi[k],same_direction=bool(xi[k]*yi[k]>0)) for k in sorted(set(xi)&set(yi)))
  keys=pd.DataFrame(molecular_match_audit(q,q,'query')) if q.get('parents') else pd.DataFrame()
  profiles_qualified=compat['compatibility'];prof=prof.merge(profiles_qualified,on=['reference_id','reference_target','source'],how='left')
  audit=dict(q.get('input_audit',q.get('upload_audit',{})),query_id=q['id'],query_source=q['source'],reference_layer=layer,subset=subset,view=requested,comparison_route=route,reference_profiles=len(chosen),nominal_candidates=int(active.target.nunique()),finite_candidates=int(active.scorable.sum()),positive_candidates=len(positive),inverse_candidates=len(inverse),source_exclusion=[q['source']],query_estimand=estimand(q),available_views={v:len(parent_views.get(v,{})) for v in 'ABCD'},comparability='Separate compatible_abundance,relative_remodeling and original exploratory routes; no equivalence assumed for incompatible estimates',original_frozen_method_unchanged=True,target_identity_used_for_selection=False,probability_calibration=False)
  audit['control_background']=assess_control_background(active,opts,q['source'],ROOT)
  tables=dict(all_rankings=active,positive=positive,inverse=inverse,all_frozen_method_rankings=rankings,profiles=prof,fingerprints=evidence,paired_features=pf,query_features=raw['query_fingerprints'],four_views=frame(view_rows),four_view_profile_scores=four,four_view_rankings=composition_rankings,compatible_rankings=compat['compatible_rankings'],comparison_eligibility=compat['compatibility'],molecular_pool_audit=frame(ann),biological_evidence=frame(bio),mapping=mapping if mapping is not None else frame([]))
  tables.update(structural_evidence=frame(structural),structural_features=frame(struct_features))
  tables['query_carrier_remodeling']=frame(carrier_values(q))
  tables['paired_carrier_remodeling']=frame([z for r in chosen for z in carrier_pairs(q,r['profile'],r['id'])])
  return dict(tables=tables,audit=audit)

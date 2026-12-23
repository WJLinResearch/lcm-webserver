"""LCM1 research candidate. One frozen mathematical implementation for Python/R/API/Web."""
from pathlib import Path
import os,json,hashlib,io,uuid,collections,functools
import numpy as np,pandas as pd
import threading
from scipy.stats import rankdata
from .runtime import frozen_runtime as pc
from .qc_reporting import QCInputError, signal_reporting
HERE=Path(__file__).parent
_ANALYSIS_LOCK=threading.RLock()
def request_scoped(fn):
 @functools.wraps(fn)
 def wrapped(*args,**kwargs):
  with _ANALYSIS_LOCK:
   try:return fn(*args,**kwargs)
   finally:pc.ns['NATIVE_CACHE'].clear()
 return wrapped

def finite(x):
 try:return np.isfinite(float(x))
 except (ValueError,TypeError):return False

def qc_component(o,base,mode,verified,seed,uploaded_control_background=False):
 co=ag=mc=rms=p90=p95=np.nan;parts=[];vals=[];v=None
 if verified and mode!='matched':
  parts=pc.halves(o)
  for a,b in parts:
   v1=make_view(a,base,mode);v2=make_view(b,base,mode);keys,x,y=pc.align(v1,v2)
   if len(keys)<pc.MIN[base]:continue
   score,_,_=pc.cos(v1,v2,base);aa,mm=pc.directional(x,y,pc.MIN[base]);vals.append([score,aa,mm])
  med=[np.nanmedian(np.array(vals)[:,i]) if vals and np.isfinite(np.array(vals)[:,i]).any() else np.nan for i in range(3)];co,ag,mc=med
  v=make_view(o,base,mode)
  # Uploaded-query policy only: reuse the exact frozen control-only bootstrap.
  # Keep the original paired profile for response and reproducibility above.
  strength_input={**o,'paired':False} if uploaded_control_background and o.get('paired') else o
  rms,p90,p95,why=pc.strength(strength_input,v,seed)
 else:why='Biological units/control mapping not verified' if not verified else 'Shared-panel denominator is pair-specific;global QC unknown'
 rep_pass=co>=.5 or ag>=.70 and mc>=.30;rep_known=finite(co) or finite(ag) and finite(mc);signal_known=finite(p95)
 rep='passed' if rep_pass else 'failed' if rep_known else 'unknown';sig='passed' if signal_known and rms>p95 else 'failed' if signal_known else 'unknown';status='failed' if 'failed' in [rep,sig] else 'passed' if rep==sig=='passed' else 'unknown'
 tier='Strong' if signal_known and rms>p95 else 'Moderate' if finite(p90) and rms>p90 else 'Weak' if finite(p90) else 'Unknown'
 return pc.clean(dict(status=status,reproducibility=rep,signal=sig,cosine=co,directional_agreement=ag,MCC=mc,signal_RMS=rms,control_P90=p90,control_P95=p95,signal_tier=tier,**signal_reporting(o,v,verified,mode,why,uploaded_control_background),partitions=len(vals),bootstrap_draws=256,seed=20261203+seed,design_verified=verified))

def make_view(o,base,mode='abundance'):
 if base in ['S1','S2','C1']:
  if base=='S2' and o.get('summary_molecular') and mode=='abundance':return dict(keys=sorted(o['summary_molecular']),e=np.array([o['summary_molecular'][k] for k in sorted(o['summary_molecular'])]),z=None)
  return pc.view(o,base,mode)
 if not pc.legal(o,base,mode):return None
 v=pc.chain.build_view(o,pc.native(o),base)
 if v['status']!='eligible':return None
 kk=sorted(v['amounts']);z=np.log2(np.column_stack([v['amounts'][k] for k in kk]))
 if mode=='study':z-=np.log2(v['full'])[:,None]
 return dict(keys=kk,e=z[:o['nq']].mean(0)-z[o['nq']:].mean(0),z=z,full=v['full'],chain_view=v)

def compare_profiles(a,b,config):
 base,mode=config.split('|');av=make_view(a,base,'abundance' if mode=='matched' else mode);bv=make_view(b,base,'abundance' if mode=='matched' else mode);kk,x,y=pc.align(av,bv)
 if len(kk)<pc.MIN[base]:return dict(score=None,shared=len(kk),status='insufficient_shared_features',features=[])
 if mode=='matched':
  if not pc.percentage(a) or not pc.percentage(b) or av.get('z') is None or bv.get('z') is None:return dict(score=None,shared=len(kk),status='percentage_input_unsupported',features=[])
  xy=[]
  for o,v in [(a,av),(b,bv)]:
   z=v['z'][:,[v['keys'].index(k) for k in kk]];den=np.exp2(z).sum(axis=1);zz=z-np.log2(den)[:,None];xy.append(zz[:o['nq']].mean(0)-zz[o['nq']:].mean(0))
  x,y=xy
 good=np.isfinite(x)&np.isfinite(y);kk=[k for k,g in zip(kk,good) if g];x=x[good];y=y[good]
 if len(kk)<pc.MIN[base]:return dict(score=None,shared=len(kk),status='insufficient_finite_features',features=[])
 weights=np.ones(len(kk))
 if '-class-' in base:
  counts=collections.Counter(k.split('|')[0] for k in kk);weights=np.array([1/counts[k.split('|')[0]] for k in kk])
 den=np.sqrt(np.sum(weights*x*x)*np.sum(weights*y*y))
 if den<=1e-14:return dict(score=None,shared=len(kk),status='zero_vector_norm',features=[])
 contributions=weights*x*y/den;score=float(np.clip(contributions.sum(),-1,1));features=[dict(lipid=k,query_response=float(xx),reference_response=float(yy),contribution=float(c),lipid_class=k.split('|')[0] if '|' in k else k.split(' ')[0]) for k,xx,yy,c in zip(kk,x,y,contributions)]
 return dict(score=score,shared=len(kk),status='eligible',features=features)

class LCM:
 def __init__(self,atlas=None):
  self.path=Path(atlas or os.environ.get('LCM_ATLAS',''));self.version=json.load(open(HERE/'version_manifest.json'))
  if not self.path.is_file():raise ValueError('Provide the controlled frozen480 catalog viaLCM_ATLAS orLCM(atlas=...)')
  if hashlib.sha256(self.path.read_bytes()).hexdigest()!=self.version['atlas_sha256']:raise ValueError('Frozen480 catalog hash mismatch')
  self.records=pc.pio.load(self.path)['records'];self.byid={r['id']:r for r in self.records};self.mem=json.load(open(HERE/'membership.json'))['per_configuration'];self.qc=pd.read_csv(HERE/'configuration_qc.csv').set_index(['profile_id','configuration']);self.qc_reasons=json.load(open(HERE/'qc_reasons.json'));self.metadata=[self.metadata_row(r) for r in self.records]
 def membership(self,config='S1|abundance',mode='formal'):
  if config not in self.mem:raise ValueError('Unknown fingerprint configuration')
  ids=set(self.mem[config])
  if mode=='formal':return ids
  if mode=='strict':return {i for i in ids if self.qc.loc[(i,config),'QC_status']=='passed'}
  if mode=='exploratory':return {r['id'] for r in self.records if r['metadata'].get('main_genetic_identity') and bool(self.qc.loc[(r['id'],config),'technical'])}
  raise ValueError('Unknown reference mode')
 def metadata_row(self,r):
  md=r['metadata'];p=r['profile'];qc=self.qc.loc[(r['id'],'S1|abundance')];nv=pc.native(p).get('S1') or {};keys=nv.get('keys',[]);doi=md.get('source_DOI') or p.get('DOI') or '';target=md.get('canonical_target') or r['target'];configs=[c for c,v in self.mem.items() if r['id'] in v]
  historical_reason=str(self.qc_reasons.get(r['id']) or qc.get('reason') or md.get('QC_reason') or 'Inspect component evidence;no missing evidence inferred')
  paired_note=signal_reporting(p,nv,True,'abundance',str(qc.get('control_procedure',''))) if p.get('paired') and not finite(qc.get('control_P95')) else {}
  display_reason=str(qc['QC_reason']) if pd.notna(qc.get('QC_reason')) else paired_note.get('reason') if historical_reason=='Missing paired sham control' else historical_reason
  return dict(historical_QC_reason=historical_reason,signal_reporting=paired_note,single_gene_identity=bool(md.get('main_genetic_identity')),id=r['id'],gene=target.split('|')[-1],target=target,species=str(md.get('taxid') or target.split('|')[0]),source_family=r['source'],DOI=str(doi),accession=str(md.get('repository_accession') or md.get('accession') or ''),context=str(md.get('context') or p.get('context') or 'Unclassified'),perturbation=str(md.get('perturbation_type') or p.get('ptype') or 'Unknown'),direction=str(md.get('functional_direction') or 'unknown'),quantification=str(md.get('quantification') or p.get('quantification') or 'unknown'),sample_level=not p.get('summary_only',False) and isinstance(p.get('nq'),int),paired=bool(p.get('paired')),treatment_samples=p.get('nq'),control_samples=p.get('nc'),QC_status=qc['QC_status'],QC_reason=display_reason,features=len(keys),lipid_classes=sorted({str(k).split(' ')[0] for k in keys}),formal=r['id'] in self.mem['S1|abundance'],strict=r['id'] in self.mem['S1|abundance'] and qc['QC_status']=='passed',exploratory=bool(md.get('main_genetic_identity')) and bool(qc['technical']),configurations=configs,perturbation_group='Drug' if r.get('layer')=='drug' else 'Knockout' if str(md.get('perturbation_type','')).upper() in ['KO','KNOCKOUT','DELETION','GENE TRAP'] else 'Knockdown' if 'KD' in str(md.get('perturbation_type','')).upper() or 'KNOCKDOWN' in str(md.get('perturbation_type','')).upper() else 'Overexpression' if 'OE' in str(md.get('perturbation_type','')).upper() or 'OVEREXP' in str(md.get('perturbation_type','')).upper() else 'Other genetic',numeric_export='controlled;redistribution clearance pending')
 def profile(self,pid,config='S1|abundance'):
  if pid not in self.byid:raise ValueError('Unknown profile')
  r=self.byid[pid];v=make_view(r['profile'],config.split('|')[0],config.split('|')[1]);q=self.qc.loc[(pid,config)].to_dict()
  metadata=next(m for m in self.metadata if m['id']==pid)
  if metadata['signal_reporting']:q={**q,'signal_reporting':metadata['signal_reporting']}
  return pc.clean(dict(metadata=metadata,QC=q,responses=[] if not v else [dict(lipid=k,response=float(x)) for k,x in zip(v['keys'],v['e'])],response_status='Partner-specific;use comparison' if config.endswith('|matched') else 'supported' if v else 'unsupported',version=self.version))
 def parse(self,text,opts):
  df=pc.old.engine.read_csv_input(text);mode=opts.get('input_mode','log2FC');mode={'fold_change':'ratio','matrix':'samples'}.get(mode,mode)
  if mode=='quantities':
   if not {'control','treatment'}.issubset(df):raise ValueError('Control/treatment values require control and treatment columns')
   mode='samples';opts={**opts,'controls':['control'],'treatments':['treatment']}
  if mode=='ratio':
   if 'fold_change' not in df:raise ValueError('Positive ratio input requires fold_change column')
   val=pd.to_numeric(df.fold_change,errors='coerce')
   if not np.isfinite(val).all() or not val.gt(0).all():raise ValueError('Fold-change ratios must be finite and strictly positive')
   df['log2FC']=np.log2(val);mode='log2FC'
  if mode not in ['log2FC','samples']:raise ValueError('Declare log2FC,ratio orsamples input mode')
  baseopts=dict(mode=mode,controls=opts.get('controls',[]),treatments=opts.get('treatments',[]),query_id=opts.get('query_id','upload'),query_source=opts.get('query_source','uploaded'),quantification=opts.get('quantification','relative_intensity_proxy'),paired=False)
  sm=opts.get('sample_metadata',[]);design_verified=False
  if mode=='samples':
   tt=baseopts['treatments'];cc=baseopts['controls']
   if isinstance(tt,str):tt=tt.split(',');baseopts['treatments']=tt
   if isinstance(cc,str):cc=cc.split(',');baseopts['controls']=cc
   used=tt+cc
   if sm:
    mp={x.get('sample_id'):x for x in sm}
    if len(mp)!=len(sm) or set(used)!=set(mp):raise QCInputError('Sample metadata must uniquely match all treatment/control columns','invalid_pair_mapping' if opts.get('paired') else 'invalid_sample_mapping')
    if any(mp[x].get('group')!=('treatment' if x in tt else 'control') for x in used):raise QCInputError('Sample metadata group mismatch','invalid_pair_mapping' if opts.get('paired') else 'invalid_sample_mapping')
    units=[mp[x].get('biological_unit') for x in used]
    if any(not x for x in units):raise ValueError('Missing biological replicate identities')
    if opts.get('paired'):
     pairs_t=[mp[x].get('pair_id') for x in tt];pairs_c=[mp[x].get('pair_id') for x in cc]
     if None in pairs_t+pairs_c or len(set(pairs_t))!=len(tt) or set(pairs_t)!=set(pairs_c):raise QCInputError('Paired sample IDs must form unique matched groups','invalid_pair_mapping' if opts.get('paired') else 'invalid_sample_mapping')
     baseopts['controls']=[cc[pairs_c.index(k)] for k in pairs_t]
     if any(mp[t]['biological_unit']!=mp[c]['biological_unit'] for t,c in zip(tt,baseopts['controls'])):raise QCInputError('Paired samples must share biological unit','invalid_pair_mapping' if opts.get('paired') else 'invalid_sample_mapping')
     if len(set(mp[t]['biological_unit'] for t in tt))!=len(tt):raise ValueError('Technical replicates cannot count as independent biological units')
    elif len(set(units))!=len(units):raise ValueError('Repeated biological units require a supported paired design')
    design_verified=bool(opts.get('biological_units_verified'))
  q,mapping=pc.old.engine.parse_uploaded(df,baseopts)
  if mode=='samples' and opts.get('paired'):
   if not sm:raise QCInputError('Paired design requires explicit matched biological-unit metadata','invalid_pair_mapping' if opts.get('paired') else 'invalid_sample_mapping')
   q['paired']=True
   # Frozen paired estimator requires aligned biological pair identities,
   # rather than the original distinct treatment/control column labels.
   q['qn']=[str(mp[x]['pair_id']) for x in baseopts['treatments']];q['cn']=list(q['qn'])
  if mode=='samples' and sm:
   ordered_t=baseopts['treatments'];ordered_c=baseopts['controls']
   if not opts.get('paired'):
    q['qn']=[str(mp[x].get('original_sample_id',x)) for x in ordered_t];q['cn']=[str(mp[x].get('original_sample_id',x)) for x in ordered_c]
   if any(mp[x].get('batch_id') is not None for x in ordered_t+ordered_c):
    if any(mp[x].get('batch_id') is None for x in ordered_t+ordered_c):raise ValueError('Batch IDs must cover every selected sample')
    q['batch_q']=[str(mp[x]['batch_id']) for x in ordered_t];q['batch_c']=[str(mp[x]['batch_id']) for x in ordered_c]
    if set(q['batch_q'])!=set(q['batch_c']):raise ValueError('Each batch requires treatment and control samples')
    batch_labels=sorted(set(q['batch_q']),key=str)
    if len(batch_labels)==1:q.pop('batch_q');q.pop('batch_c')
    elif len(batch_labels)==2:
     batch_codes={label:i+1 for i,label in enumerate(batch_labels)}
     q['batch_q']=[batch_codes[x] for x in q['batch_q']];q['batch_c']=[batch_codes[x] for x in q['batch_c']]
    else:raise ValueError('The frozen response estimator supports at most two batch strata')
  if mode=='log2FC':
   mm={str(m['molecular']):float(df.iloc[int(m['input_row'])-2].log2FC) for m in mapping.to_dict('records') if m['status']=='retained' and m.get('molecular') and not pd.isna(m['molecular'])}
   if mm:q['summary_molecular']=mm
  return q,mapping,design_verified
 @request_scoped
 def analyze(self,text,options=None):
  opts=dict(options or {});config=opts.get('configuration','S1|abundance');refmode=opts.get('reference_mode','formal');allowed=self.membership(config,refmode);tax=str(opts.get('species','10090'));direction=opts.get('direction','LOF')
  if direction not in ['LOF','GOF']:raise ValueError('Functional direction must beLOForGOF')
  q,mapping,verified=self.parse(text,opts);base,mode=config.split('|');qv=make_view(q,base,'abundance' if mode=='matched' else mode)
  if not qv:raise ValueError('Unsupported configuration for this input scale/structural resolution;percentages andchains require appropriate quantitative samples')
  if not np.isfinite(qv['e']).all() or np.linalg.norm(qv['e'])<=1e-14:raise ValueError('Zero-norm ornonfinite query fingerprint')
  seed=int(opts.get('qc_seed',0))
  if not 0<=seed<=2**32-20261204:raise ValueError('Invalid QC seed offset')
  qc=qc_component(q,base,mode,verified,seed,uploaded_control_background=True)
  if opts.get('known_failed_qc'):qc['status']='failed';qc['reason']='User-declared prior failed QC;exploratory comparison only'
  rows=[];pairdetails={}
  for r in self.records:
   md=r['metadata'];target=md.get('canonical_target') or r['target']
   if r['id'] not in allowed or target.split('|')[0]!=tax or md.get('functional_direction')!=direction or r['source']==q['source']:continue
   detail=compare_profiles(q,r['profile'],config);pairdetails[r['id']]=detail
   rows.append(dict(reference_id=r['id'],target=target,source_family=r['source'],score=detail['score'],shared=detail['shared'],status=detail['status'],QC_status=self.qc.loc[(r['id'],config),'QC_status'],DOI=str(md.get('source_DOI') or '')))
  pp=pd.DataFrame(rows);rankings=[];source_scores=[];gene_contrib=[];pair_contrib=[];warnings=[]
  if qc['status']!='passed':warnings.append('Biological QC '+qc['status']+': '+qc['reason'])
  if refmode=='exploratory':warnings.append('Exploratory reference includes biological QC failures and incomplete evidence')
  if len(pp):
   fin=pp[pp.score.notna()]
   if len(fin):
    ss=fin.groupby(['target','source_family']).agg(score=('score','mean'),profiles=('reference_id','size'),shared=('shared','mean')).reset_index();source_scores=ss.to_dict('records');gg=ss.groupby('target').agg(score=('score','mean'),source_families=('source_family','size')).reset_index();gg['rank']=rankdata(-gg.score,method='average');rankings=gg.sort_values(['rank','target']).to_dict('records')
    target=opts.get('explain_target',rankings[0]['target']);selected=fin[fin.target.eq(target)];contributions=collections.defaultdict(float);nfamily=selected.source_family.nunique()
    for family,g in selected.groupby('source_family'):
     for pair in g.itertuples():
      weight=1/(nfamily*len(g))
      for c in pairdetails[pair.reference_id]['features']:contributions[c['lipid']]+=c['contribution']*weight
    gene_contrib=[dict(lipid=k,contribution=v,target=target,level='source-balanced gene',lipid_class=k.split('|')[0] if '|' in k else k.split(' ')[0]) for k,v in sorted(contributions.items(),key=lambda kv:-abs(kv[1]))]
    if len(selected):
     best=selected.sort_values('score',ascending=False).iloc[0];pair_contrib=[dict(**v,reference_id=best.reference_id,level='individual pair') for v in pairdetails[best.reference_id]['features']]
     score=next(x['score'] for x in rankings if x['target']==target);assert abs(sum(contributions.values())-score)<1e-10
  if not rankings:warnings.append('No scoreable match;no forced ranking')
  elif rankings[0]['score']<=0:warnings.append('Best signed similarity is nonpositive;not a correctness probability')
  return pc.clean(dict(analysis_id=str(uuid.uuid4()),version=self.version,reference_mode=refmode,reference_profiles=len(allowed),configuration=config,minimum_features=pc.MIN[base],recognized_lipids=int(mapping.status.eq('retained').sum()),QC=qc,warnings=warnings,rankings=rankings,source_scores=source_scores,pairs=rows,mapping=mapping.to_dict('records'),gene_contributions=gene_contrib,pair_contributions=pair_contrib,scoreable_candidate_genes=len(rankings),privacy='Request handled in memory;rawuploads andresults are not retained',interpretation='Exploratory candidate ranking;not causality or calibrated gene probability'))

 @request_scoped
 def compatibility(self,text,options=None):
  opts=dict(options or {});q,mapping,verified=self.parse(text,opts);rows=[]
  for config in pc.CIDS:
   v=None
   base,mode=config.split('|')
   try:
    v=make_view(q,base,'abundance' if mode=='matched' else mode)
    if v is None:reason='Input scale,denominator or structural resolution unsupported'
    elif mode=='matched' and (not pc.percentage(q) or v.get('z') is None):reason='Shared-panel Percentage requires sample-level additive quantities'
    elif len(v['keys'])<pc.MIN[base]:reason='Too few recognized features for this fingerprint'
    elif not np.isfinite(v['e']).all() or np.linalg.norm(v['e'])<=1e-14:reason='Nonfinite or zero-norm response'
    else:reason=''
   except (ValueError,KeyError,AssertionError):reason='Unsupported quantity/structural mapping'
   rows.append(dict(configuration=config,compatible=not bool(reason),reason=reason,query_features=len(v['keys']) if 'v' in locals() and v else 0,reference_profiles=len(self.membership(config,opts.get('reference_mode','formal')))))
  return dict(configurations=rows,recognized=int(mapping.status.eq('retained').sum()),version=self.version,comparison_requirement='Compatibility does not guarantee15 shared species with a reference')

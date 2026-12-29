"""Website orchestration only. All scores, QC and fusion call the frozen package."""
import copy,hashlib,json,time,collections,io,contextlib,os
from pathlib import Path
import pandas as pd
import numpy as np
from flask import request,jsonify
import lcm_v1.core as core
from lcm_v1.integration import established,hierarchical_weights,fuse
from atlas_summary import CatalogQuery,saved_qc

class PreparedQuery(CatalogQuery):
 def __init__(self,model,prepared):self.model=model;self.prepared=prepared
 def parse(self,text,options):return self.prepared
 analyze_profiles=core.LCM.analyze_profiles

# Scoped under the engine's own lock. Memoization stores exactly the unchanged
# function outputs for this query/configuration; reference and pair math stay native.
@contextlib.contextmanager
def reuse_query(query,reference_cache=None):
 views={};qc={};original_view=core.make_view;original_qc=core.qc_component
 def view(o,b,m='abundance'):
  if o is not query:return reference_cache.get(o,b,m,original_view) if reference_cache is not None else original_view(o,b,m)
  key=(b,m)
  if key not in views:views[key]=original_view(o,b,m)
  return views[key]
 def quality(o,b,m,*args,**kwargs):
  if o is not query:return original_qc(o,b,m,*args,**kwargs)
  key=(b,m,str(args),str(sorted(kwargs.items())))
  if key not in qc:qc[key]=original_qc(o,b,m,*args,**kwargs)
  return copy.deepcopy(qc[key])
 core.make_view=view;core.qc_component=quality
 try:yield views
 finally:core.make_view=original_view;core.qc_component=original_qc

def prepare(model,text,opts):
 pid=opts.get('atlas_query_id')
 if pid:
  a=CatalogQuery(model,pid);q,mp,verified=a.parse('',opts)
 else:q,mp,verified=model.parse(text,opts)
 return q,mp,verified

def plan(model,prepared,opts):
 adapter=PreparedQuery(model,prepared);compat=adapter.compatibility('',opts);chosen=opts.get('fingerprint_scope','all');cid=opts.get('configuration','S1|abundance');tier=opts.get('reference_mode','formal')
 selected_ids=opts.get('selected_configurations',[])
 if chosen not in ['single','all','selected']:raise ValueError('Unknown fingerprint scope')
 if chosen=='selected':
  valid={c['configuration'] for c in compat['configurations']}
  if not isinstance(selected_ids,list) or not selected_ids or any(not isinstance(c,str) or c not in valid for c in selected_ids) or len(selected_ids)>58:raise ValueError('Select valid fingerprint configurations')
 organisms=opts.get('organisms','all');directions=opts.get('directions','both');meta={m['id']:m for m in model.metadata};q=prepared[0];contexts={};tasks=[];states=[]
 for c in compat['configurations']:
  selected=chosen=='all' or (chosen=='selected' and c['configuration'] in selected_ids) or (chosen=='single' and c['configuration']==cid)
  for pid in model.membership(c['configuration'],tier):
   m=meta[pid];tax=m['species'];direction=m['direction']
   if organisms!='all' and tax not in (['9606','10090'] if organisms=='both' else [str(organisms)]):continue
   if direction not in ['LOF','GOF'] or directions!='both' and direction!=directions or m['source_family']==q['source']:continue
   key=(tax,direction);contexts.setdefault(key,{})[c['configuration']]=contexts.setdefault(key,{}).get(c['configuration'],0)+1
 for (tax,direction),counts in sorted(contexts.items()):
  for c in compat['configurations']:
   selected=chosen=='all' or (chosen=='selected' and c['configuration'] in selected_ids) or (chosen=='single' and c['configuration']==cid);n=counts.get(c['configuration'],0)
   status='Not selected' if not selected else 'Input ineligible' if not c['compatible'] else 'No eligible references' if not n else 'Pending'
   states.append(dict(configuration=c['configuration'],species=tax,direction=direction,reference_mode=tier,reference_profiles=n,status=status,reason=c['reason'] if not c['compatible'] else 'No reference after context and study exclusions' if not n else '',query_features=c['query_features']))
 for c in compat['configurations']:
  ctx=[dict(species=s['species'],direction=s['direction'],reference_mode=tier,reference_profiles=s['reference_profiles']) for s in states if s['configuration']==c['configuration'] and s['status']=='Pending']
  if ctx:tasks.append(dict(configuration=c['configuration'],_unified=True,contexts=ctx,**{k:v for k,v in opts.items() if k not in ['configuration','contexts','_unified']}))
 mp=prepared[1];native=next((m for m in model.metadata if m['id']==opts.get('atlas_query_id')),None);retained=int(mp.status.eq('retained').sum()) if len(mp) else native['features'] if native else len(prepared[0].get('summary_effect',{}))
 return dict(configurations=compat['configurations'],states=states,tasks=tasks,contexts=[dict(species=k[0],direction=k[1],reference_mode=tier) for k in sorted(contexts)],input_origin='Atlas prepared profile' if native else 'User upload',input_records=native['features'] if native else len(mp),parsed_records=retained,unparsed_records=len(mp)-retained if len(mp) else 0,mapping=core.pc.clean(mp.to_dict('records')),query_profile_id=opts.get('atlas_query_id','upload'),version=model.version,include_integrated=bool(opts.get('include_integrated')) and tier=='formal' and chosen!='single' and len(tasks)>1,planned_combinations=sum(len(t['contexts']) for t in tasks))

def packed(prepared):
 q,m,v=prepared;return dict(query=core.pc.pio.encode(q),mapping=core.pc.clean(m.to_dict('records')),verified=v)
def unpacked(p):return core.pc.pio.decode(p['query']),pd.DataFrame(p['mapping'],columns=['status','original','reason'] if not p['mapping'] else None),p['verified']

def execute(model,opts):
 prepared=unpacked(opts['_prepared']);adapter=PreparedQuery(model,prepared);results=[];start=time.perf_counter()
 from reference_views import for_model
 with core._ANALYSIS_LOCK,reuse_query(prepared[0],for_model(model)) as query_views:
  for ctx in opts['contexts']:
   o={k:v for k,v in opts.items() if k not in ['_prepared','contexts','_unified']};o.update(ctx,analysis_mode='manual')
   try:
    d=adapter.analyze('',o)
    if opts.get('atlas_query_id'):
     d['QC']=saved_qc(model,opts['atlas_query_id'],opts['configuration'])
     d['warnings']=[w for w in d['warnings'] if not w.startswith('Biological QC ')]
     if d['QC']['status']!='passed':d['warnings'].append('Biological QC '+d['QC']['status']+': '+d['QC']['reason'])
    # Mapping/feature evidence is large. Keep the exact top explanation already
    # returned by the engine; input mapping is held once in the job plan.
    d['reference_profiles']=ctx['reference_profiles'];d['scored_reference_profiles']=sum(p['score'] is not None for p in d['pairs']);d['mapping']=[];d['query_profile_id']=opts.get('atlas_query_id','upload');d['prepared_query']=True
    results.append(dict(configuration=opts['configuration'],species=ctx['species'],direction=ctx['direction'],options=o,data=d))
   except (ValueError,KeyError,AssertionError):results.append(dict(configuration=opts['configuration'],species=ctx['species'],direction=ctx['direction'],options=o,error='Analysis failed; review eligibility and overlap'))
 base,mode=opts['configuration'].split('|');v=query_views.get((base,'abundance' if mode=='matched' else mode));view={k:v[k] for k in ['keys','e','z','_minimum_features'] if v and k in v};meta={k:prepared[0][k] for k in ['nq','nc','qn','cn','paired','batch_q','batch_c','quantification','summary_only','_verified_semquant_percentage'] if k in prepared[0]};
 return dict(context_results=results,query_view=core.pc.pio.encode(view),query_meta=core.pc.clean(meta),configuration=opts['configuration'],elapsed_ms=(time.perf_counter()-start)*1000,version=model.version)

def integrated_from(analyses,model,plan):
 if not plan.get('include_integrated'):return []
 grouped=collections.defaultdict(dict)
 for a in analyses:
  for row in a.get('data',{}).get('context_results',[]):
   if row.get('data'):grouped[(row['species'],row['direction'])][row['configuration']]=row['data']
 out=[]
 for (tax,direction),data in grouped.items():
  expected={s['configuration'] for s in plan['states'] if s['species']==tax and s['direction']==direction and s['status']=='Pending' and not s['configuration'].endswith('|matched') and established(s['configuration'])}
  if not expected.issubset(data):continue
  eligible={c:d for c,d in data.items() if c in expected and any(p.get('shared',0)>=d['minimum_features'] for p in d['pairs'])}
  if len(eligible)<2:continue
  weights=hierarchical_weights(list(eligible));ranks={c:{r['target']:r['rank'] for r in d['rankings']} for c,d in eligible.items()};available={c:{p['target'] for p in d['pairs']} for c,d in eligible.items()};ranked=fuse(ranks,weights,available)
  out.append(dict(species=tax,direction=direction,reference_mode='formal',query_profile_id=plan['query_profile_id'],data=dict(analysis_mode='integrated',configuration='Integrated',algorithm='hierarchical_weighted_RRF_k10',rankings=ranked,weights=weights,configuration_results=eligible,configuration_eligibility=[dict(configuration=s['configuration'],eligible=s['configuration'] in eligible,reason=('Shared-panel excluded from main quality-aware integration' if s['configuration'].endswith('|matched') else 'Configuration biological QC method not established' if not established(s['configuration']) else s['reason'] or 'No technically eligible shared-feature pair' if s['configuration'] not in eligible else '')) for s in plan['states'] if s['species']==tax and s['direction']==direction],warnings=['Exploratory weighted RRF; not a probability or an accuracy improvement.'],coverage_diagnostics={},version=model.version,QC={'status':'configuration_specific'},reference_mode='formal')))
 return out

def register_unified(app,model):
 service=app.extensions['lcm_jobs']
 @app.post('/api/unified/plan',endpoint='unified_plan')
 def preview():
  b=request.get_json();o=b.get('options',{})
  with core._ANALYSIS_LOCK:
   p=prepare(model,b.get('csv',''),o);d=plan(model,p,o)
  return jsonify(core.pc.clean(d))
 @app.post('/api/unified/jobs',endpoint='unified_create')
 def create():
  service.cleanup(limit=20)
  maximum=int(os.environ.get('LCM_MAX_RETAINED_JOBS','1000'))
  if len(service.store.keys(maximum+1))>=maximum:return jsonify(error='Private job capacity reached'),429,{'Retry-After':'60'}
  b=request.get_json();o=b.get('options',{});text=b.get('csv','') or ('Atlas profile '+str(o.get('atlas_query_id')))
  with core._ANALYSIS_LOCK:
   p=prepare(model,text,o);d=plan(model,p,o)
  # Immutable execution metadata: saved in the private job plan and exports.
  # This does not change parsing, eligibility, QC, similarity or ranking.
  d['input_snapshot']=dict(label=str(b.get('input_label') or 'Uploaded/pasted signature')[:160],csv_sha256=hashlib.sha256(text.encode()).hexdigest(),input_records=d['input_records'],options=copy.deepcopy(o))
  if not d['tasks']:return jsonify(error='No eligible configuration-context combinations',plan=d),400
  # 58 configuration batches maximum; each batch contains separately labelled
  # contexts. Existing task, object, lease and storage limits remain unchanged.
  prepared_payload=packed(p)
  from job_store import encoded
  encoded(dict(prepared=prepared_payload,plan=d))
  receipt=service.create(text,d['tasks'],request.headers.get('Authorization','').removeprefix('Bearer ') or None,request.headers.get('Idempotency-Key'))
  state,g=service.authorized(receipt['id'],receipt['token'])
  if 'prepared' not in state:
   state['prepared']=prepared_payload;state['plan']=d;service.store.write(receipt['id'],state,g)
  return jsonify(receipt)
 @app.post('/api/jobs/<jid>/explain',endpoint='unified_explain')
 @core.request_scoped
 def explain(jid):
  state,_=service.authorized(jid,request.headers.get('Authorization','').removeprefix('Bearer '));b=request.get_json();cid=b.get('configuration');target=b.get('target');tax=str(b.get('species'));direction=b.get('direction')
  batch=next((a.get('data',{}) for a in state.get('analyses',[]) if a.get('configuration')==cid),None)
  if not batch:raise ValueError('Configuration result is unavailable')
  row=next((r for r in batch.get('context_results',[]) if r['species']==tax and r['direction']==direction and r.get('data')),None)
  if not row:raise ValueError('Context result is unavailable')
  d=row['data'];rank=next((r for r in d['rankings'] if r['target']==target),None)
  if not rank:raise ValueError('Target has no score in this context')
  if d.get('gene_contributions') and d['gene_contributions'][0].get('target')==target:return jsonify(dict(gene_contributions=d['gene_contributions'],pair_contributions=d['pair_contributions']))
  if not batch.get('query_view'):raise ValueError('This archived result retained lipid details only for its original selected target. Source evidence and complete ranks remain available.')
  with core._ANALYSIS_LOCK:
   v=core.pc.pio.decode(batch['query_view']);meta=batch['query_meta'];base,mode=cid.split('|');pairs=pd.DataFrame([p for p in d['pairs'] if p['target']==target and p['score'] is not None]);contributions=collections.defaultdict(float);family_count=pairs.source_family.nunique();details={}
   for family,g in pairs.groupby('source_family'):
    for pair in g.itertuples():
     ref=model.byid[pair.reference_id]['profile'];rv=core.make_view(ref,base,'abundance' if mode=='matched' else mode);detail=core.compare_views(meta,v,ref,rv,cid);details[pair.reference_id]=detail
     weight=1/(family_count*len(g))
     for c in detail['features']:contributions[c['lipid']]+=c['contribution']*weight
   gene=[dict(lipid=k,contribution=value,target=target,level='source-balanced gene',lipid_class=k.split('|')[0] if '|' in k else core.pc.properties(k)['class']) for k,value in sorted(contributions.items(),key=lambda kv:-abs(kv[1]))];best=pairs.sort_values('score',ascending=False).iloc[0];pair=[dict(**f,reference_id=best.reference_id,level='individual pair') for f in details[best.reference_id]['features']];assert abs(sum(contributions.values())-rank['score'])<1e-10
   core.pc.ns['NATIVE_CACHE'].clear()
  return jsonify(core.pc.clean(dict(gene_contributions=gene,pair_contributions=pair)))
 app.extensions['unified_integrated']=lambda state:integrated_from(state.get('analyses',[]),model,state.get('plan',{}))

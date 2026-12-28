"""Bounded Atlas-result batches over the existing private job service and cache.

No new numerical definitions: each configuration calls native_analysis unchanged.
"""
import os
from flask import request,jsonify
from atlas_summary import CatalogQuery,native_analysis
from lcm_v1.core import pc,_ANALYSIS_LOCK

BATCH_SIZE=6

def execute(app,model,options):
 rows=[]
 for cid in options['configurations']:
  opts=dict(atlas_query_id=options['atlas_query_id'],configuration=cid,reference_mode='atlas',analysis_mode='manual',species=options['species'],direction=options['direction'])
  try:row=dict(data=native_analysis(app,model,opts))
  except (ValueError,KeyError,AssertionError):row=dict(error='Analysis failed; review configuration eligibility and shared features')
  rows.append(dict(configuration=cid,species=opts['species'],direction=opts['direction'],options=opts,**row))
 return dict(context_results=rows,version=model.version)

def register_atlas_fingerprint_jobs(app,model):
 service=app.extensions['lcm_jobs']
 @app.post('/api/atlas-fingerprint-jobs',endpoint='atlas_fingerprint_create')
 def create():
  b=request.get_json();pid=b.get('profile_id');meta=next((m for m in model.metadata if m['id']==pid),None)
  if meta is None:raise ValueError('Choose an existing Atlas profile')
  available=b.get('available',[])
  if not isinstance(available,list) or any(c not in model.mem for c in available):raise ValueError('Invalid saved configuration IDs')
  with _ANALYSIS_LOCK:compat=CatalogQuery(model,pid).compatibility('',{'reference_mode':'atlas'})
  configs=compat['configurations'];selected=[c['configuration'] for c in configs if c['compatible'] and c['configuration'] not in available]
  selected.sort(key=lambda c:0 if c=='S1|abundance' else 1)
  states=[dict(configuration=c['configuration'],species=meta['species'],direction=meta['direction'],reference_mode='atlas',reference_profiles=len(model.metadata)-1,query_features=c['query_features'],status='Input ineligible' if not c['compatible'] else 'Scored' if c['configuration'] in available else 'Pending',reason=c['reason']) for c in configs]
  plan=dict(native_atlas=True,query_profile_id=pid,query_features=meta['features'],input_records=meta['features'],parsed_records=meta['features'],configurations=configs,contexts=[dict(species=meta['species'],direction=meta['direction'],reference_mode='atlas')],states=states,planned_combinations=len(selected),version=model.version)
  if not selected:return jsonify(status='completed',plan=plan,completed=0,tasks=[],analyses=[])
  tasks=[dict(_atlas_batch=True,atlas_query_id=pid,configuration='Atlas fingerprint batch',configurations=selected[i:i+BATCH_SIZE],species=meta['species'],direction=meta['direction'],reference_mode='atlas') for i in range(0,len(selected),BATCH_SIZE)]
  service.cleanup(limit=20)
  if len(service.store.keys(int(os.environ.get('LCM_MAX_RETAINED_JOBS','1000'))+1))>=int(os.environ.get('LCM_MAX_RETAINED_JOBS','1000')):return jsonify(error='Private job capacity reached'),429,{'Retry-After':'60'}
  receipt=service.create('Atlas profile: '+pid,tasks,request.headers.get('Authorization','').removeprefix('Bearer ') or None,request.headers.get('Idempotency-Key'))
  state,g=service.authorized(receipt['id'],receipt['token'])
  if 'plan' not in state:
   state['plan']=plan;service.store.write(receipt['id'],state,g)
  return jsonify(pc.clean(dict(**receipt,plan=plan)))

 # Selected-profile summaries use the same persisted directed Atlas comparisons.
 # Lipid-level details remain available only through the existing pair endpoint.
 @app.post('/api/cached-profile-comparisons',endpoint='cached_profile_comparisons')
 def comparisons():
  from atlas_ranking_cache import reader
  b=request.get_json();ids=b.get('ids',[])
  if not isinstance(ids,list) or not 2<=len(ids)<=6 or len(set(ids))!=len(ids) or any(pid not in model.byid for pid in ids):raise ValueError('Choose 2–6 distinct Atlas profiles')
  loader=app.extensions.get('lcm_selected_comparison_cache')
  if loader is None:loader=reader(model);app.extensions['lcm_selected_comparison_cache']=loader
  raw={pid:loader(pid) for pid in ids};saved={pid:{cid:{r['reference_id']:r for r in d['rows']} for cid,d in raw[pid].items()} for pid in ids};meta={m['id']:m for m in model.metadata};qc=model.qc['QC_status'].to_dict();results=[]
  for cid in model.mem:
   pairs=[]
   for i,a in enumerate(ids):
    for other in ids[i+1:]:
     row=saved[a].get(cid,{}).get(other)
     if row is None:
      # Do not compute missing pairwise results on this saved-result endpoint.
      score=None;shared=0;status='Configuration not eligible for the selected query profile'
     else:score=row['score'];shared=row['shared_features'];status=row['status']
     pairs.append(dict(left=a,right=other,score=score,shared=shared,status=status,QC=[qc[(a,cid)],qc[(other,cid)]],context_warning='Different biological contexts; interpret this comparison descriptively.' if meta[a]['context']!=meta[other]['context'] else 'Same recorded context'))
   results.append(dict(configuration=cid,pairs=pairs))
  return jsonify(pc.clean(dict(version=model.version,results=results,eligibility={pid:getattr(raw[pid],'configurations',None) for pid in ids},source='saved_Atlas_rankings')))

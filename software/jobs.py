"""Private resumable jobs; local CAS or production GCS object backend."""
import os,threading,time,hashlib
from flask import request,jsonify
from job_store import configured_store,Conflict,Unavailable,TooLarge
from job_service import JobService,Hidden,Busy,Invalid

def register_jobs(app,model,presentation):
 store=configured_store()
 service=JobService(store,model.version,ttl=int(os.environ.get('LCM_JOB_TTL_SECONDS','86400')),lease_seconds=int(os.environ.get('LCM_JOB_LEASE_SECONDS','660')),heartbeat_seconds=int(os.environ.get('LCM_JOB_HEARTBEAT_SECONDS','60')))
 app.extensions['lcm_jobs']=service
 def token():return request.headers.get('Authorization','').removeprefix('Bearer ')
 def annotate(text,opts):
  if opts.get('_atlas_batch'):
   from atlas_fingerprint_jobs import execute
   return execute(app,model,opts)
  if opts.get('_unified'):
   from unified_analysis import execute
   return execute(model,opts)
  if opts.get('atlas_query_id'):
   from atlas_summary import native_analysis
   result=native_analysis(app,model,opts)
  else:result=model.analyze(text,opts)
  for pair in result.get('pairs',[]):
   src=presentation['sources'].get(pair.get('source_family'),{})
   if not pair.get('DOI') and src.get('DOIs'):pair['DOI']=src['DOIs'][0]
   pair['source_links']=src.get('urls',[])
  return result
 @app.errorhandler(Hidden)
 def hidden(e):return jsonify(error='Job not found or expired'),404
 @app.errorhandler(Busy)
 @app.errorhandler(Conflict)
 def busy(e):return jsonify(error='Job is processing or changed; reopen or retry the same configuration'),409,{'Retry-After':'2'}
 @app.errorhandler(Unavailable)
 def unavailable(e):return jsonify(error='Job storage temporarily unavailable; reopen the private bookmark'),503,{'Retry-After':'5'}
 @app.errorhandler(Invalid)
 def invalid(e):return jsonify(error=str(e)),400
 @app.errorhandler(TooLarge)
 def too_large(e):return jsonify(error='Result storage limit; download completed results and submit fewer configurations'),413
 @app.post('/api/jobs')
 def create():
  body=request.get_json()
  if not isinstance(body,dict):raise Invalid('JSON object required')
  # Advisory capacity, in addition to strict request/upload/object limits. Not a
  # distributed financial cap. CAS protects each job, not this bounded listing.
  service.cleanup(limit=20)
  maximum=int(os.environ.get('LCM_MAX_RETAINED_JOBS','1000'))
  key=request.headers.get('Idempotency-Key');already_exists=False
  if key:
   from job_store import Missing
   try:store.read(hashlib.sha256(('LCM-job-id:'+key).encode()).hexdigest()[:32]);already_exists=True
   except Missing:pass
  if not already_exists and len(store.keys(maximum+1))>=maximum:return jsonify(error='Private job capacity reached; retry after expiry'),429,{'Retry-After':'60'}
  result=service.create(body.get('csv',''),body.get('tasks'),token() or None,request.headers.get('Idempotency-Key'))
  return jsonify(result),200 if result['reused'] else 201
 @app.get('/api/jobs/<jid>')
 def status(jid):
  state=service.status(jid,token())
  if state.get('plan'):state['integrations']=app.extensions['unified_integrated'](state)
  return jsonify(state)
 @app.post('/api/jobs/<jid>/advance')
 def advance(jid):
  body=request.get_json(silent=True) or {}
  return jsonify(service.advance(jid,token(),body.get('expected_index'),body.get('request_id'),annotate))
 @app.delete('/api/jobs/<jid>')
 def delete(jid):service.delete(jid,token());return jsonify(status='deleted')
 if os.environ.get('LCM_JOB_BACKEND','local')=='local':
  def janitor():
   while True:
    time.sleep(60)
    try:service.cleanup()
    except (Unavailable,Conflict):pass
  threading.Thread(target=janitor,daemon=True,name='lcm-expiry').start()

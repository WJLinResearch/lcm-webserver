from flask import request,jsonify,g
import collections,threading,time,os

def configure_security(app,model):
 lock=threading.Lock();buckets={};limit=int(os.environ.get('LCM_ANALYSIS_RATE_LIMIT','20'));window=60.;retention=120.
 if os.environ.get('LCM_DEPLOYMENT_MODE')=='production' and os.environ.get('LCM_ACCESS_MODE') not in ['private_iam','public_author_approved']:raise RuntimeError('Productionrequires explicit privateIAM orauthorapprovedpublicaccess configuration')
 def charge(kind):
  key=(request.remote_addr,kind);now=time.monotonic();cap=limit if kind=='analysis' else 300
  with lock:
   for k in list(buckets):
    if not buckets[k] or now-buckets[k][-1]>retention:buckets.pop(k,None)
   q=buckets.setdefault(key,collections.deque())
   while q and now-q[0]>=window:q.popleft()
   if len(q)>=cap:return jsonify(error='Request rate limit reached;retry after the stated interval'),429,{'Retry-After':str(max(1,int(window-(now-q[0]))+1))}
   q.append(now)
 # The legacy ranking route charges this before computing a cache miss.
 # Saved rankings use the existing bounded read allowance, not the compute budget.
 app.extensions['lcm_charge_analysis']=lambda:charge('analysis')
 @app.before_request
 def protect():
  if request.path.startswith('/api/') and request.method in ['GET','HEAD','POST','PUT','DELETE']:
   origin=request.headers.get('Origin');own=request.host_url.rstrip('/')
   if origin and origin!=own and origin!='https://'+request.host:return jsonify(error='Submit analysis from this LCM origin'),403
  if request.path.startswith('/api/'):
   expensive=request.method=='POST' or request.path.startswith('/api/legacy/detail') or request.path.startswith('/api/gene') or request.path.startswith('/api/lipids')
   limited=charge('analysis' if expensive else 'read')
   if limited is not None:return limited
  if request.path.startswith('/api/') and request.path!='/api/health' and not request.path.startswith('/api/jobs'):
   from lcm_v1.core import _ANALYSIS_LOCK
   _ANALYSIS_LOCK.acquire();g.lcm_math_lock=True
 @app.after_request
 def headers(resp):
  resp.headers.update({'Cache-Control':'no-store','X-Content-Type-Options':'nosniff','Referrer-Policy':'no-referrer','X-Frame-Options':'SAMEORIGIN','Permissions-Policy':'camera=(),microphone=(),geolocation=()','Content-Security-Policy':"default-src 'self'; script-src 'self'; style-src 'self' 'unsafe-inline'; img-src 'self' data: blob:; font-src 'self'; connect-src 'self'; frame-src 'self'; frame-ancestors 'self'; object-src 'none'; base-uri 'self'"})
  if request.is_secure or request.headers.get('X-Forwarded-Proto')=='https':resp.headers['Strict-Transport-Security']='max-age=31536000'
  # Theprofile fingerprint cache maycontain a transient uploadedquery;neverretainit.
  from lcm_v1.core import pc
  if getattr(g,'lcm_math_lock',False):pc.ns['NATIVE_CACHE'].clear()
  # Transport optimization only; private/no-store and access controls remain intact.
  if resp.mimetype in ['application/json','text/javascript','application/javascript','text/css','text/html']:
   resp.vary.add('Accept-Encoding')
   if request.method!='HEAD' and resp.status_code==200 and 'Range' not in request.headers and request.accept_encodings['gzip']>0 and not resp.headers.get('Content-Encoding'):
    import gzip
    resp.direct_passthrough=False;data=resp.get_data()
    if len(data)>2048:
     zipped=gzip.compress(data,compresslevel=1,mtime=0)
     if len(zipped)<len(data):
      resp.set_data(zipped);resp.headers['Content-Encoding']='gzip'
      etag=resp.get_etag()[0]
      if etag:resp.set_etag(etag,weak=True)
  return resp

 @app.teardown_request
 def release_math_lock(error=None):
  if getattr(g,'lcm_math_lock',False):
   from lcm_v1.core import _ANALYSIS_LOCK
   g.lcm_math_lock=False;_ANALYSIS_LOCK.release()

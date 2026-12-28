"""Token-authenticated, CAS-published, fenced lease state machine.

Numeric execution remains in the existing engine; stale workers may consume CPU
but cannot publish a result after lease expiry/replacement, deletion or expiry.
"""
import copy,hashlib,hmac,json,re,secrets,time,threading
from job_store import Conflict,Missing,Unavailable,TooLarge

class Hidden(Exception):pass
class Busy(Exception):pass
class Invalid(Exception):pass

class JobService:
 def __init__(self,store,version,clock=time.time,ttl=86400,lease_seconds=660,heartbeat_seconds=60):
  if not 60<=ttl<=604800 or lease_seconds<=0:raise ValueError('Invalid job retention/lease setting')
  self.store=store;self.version=version;self.clock=clock;self.ttl=ttl;self.lease_seconds=lease_seconds;self.heartbeat_seconds=heartbeat_seconds
 @staticmethod
 def digest(token):return hashlib.sha256(('LCM-job-token-v1:'+token).encode()).hexdigest()
 @staticmethod
 def token_valid(token):return isinstance(token,str) and bool(re.fullmatch(r'[A-Za-z0-9_-]{32,128}',token))
 def create(self,text,tasks,token=None,idempotency_key=None):
  if not isinstance(text,str) or not text.strip() or len(text.encode())>12*1024**2 or not isinstance(tasks,list) or not 1<=len(tasks)<=180 or not all(isinstance(x,dict) for x in tasks):raise Invalid('CSV and 1–180 option objects required')
  if idempotency_key and (not re.fullmatch(r'[A-Za-z0-9_-]{16,80}',idempotency_key) or not self.token_valid(token)):raise Invalid('Idempotent creation requires a stable random key and bearer token')
  if token is not None and not self.token_valid(token):raise Invalid('Invalid job access token')
  token=token or secrets.token_urlsafe(32);jid=hashlib.sha256(('LCM-job-id:'+idempotency_key).encode()).hexdigest()[:32] if idempotency_key else secrets.token_hex(16)
  fingerprint=hashlib.sha256(json.dumps([text,tasks],sort_keys=True,allow_nan=False,separators=(',',':')).encode()).hexdigest();now=self.clock()
  d=dict(schema=2,id=jid,token_digest=self.digest(token),request_digest=fingerprint,csv=text,tasks=copy.deepcopy(tasks),analyses=[],status='queued',created=now,expires=now+self.ttl,lease=None,lease_epoch=0,version=self.version,completed_requests=[])
  try:self.store.write(jid,d,0);reused=False
  except Conflict:
   old,_=self.authorized(jid,token)
   if old['request_digest']!=fingerprint:raise Invalid('Idempotency key was already used for different input')
   d=old;reused=True
  return dict(id=jid,token=token,result_fragment='#analyze?job='+jid+'.'+token,status=d['status'],expires=d['expires'],reused=reused)
 def authorized(self,jid,token):
  if not re.fullmatch(r'[a-f0-9]{32}',str(jid)) or not self.token_valid(token):raise Hidden()
  for _ in range(12):
   try:d,g=self.store.read(jid)
   except Missing:raise Hidden() from None
   if not hmac.compare_digest(self.digest(token),d.get('token_digest','')):raise Hidden()
   if d.get('status') in ['deleted','expired']:raise Hidden()
   if self.clock()>=d['expires']:
    try:self.store.write(jid,self.tombstone(d,'expired'),g)
    except Conflict:continue
    raise Hidden()
   return d,g
  raise Busy()
 def tombstone(self,d,status):
  now=self.clock()
  return dict(schema=2,id=d['id'],token_digest=d['token_digest'],status=status,expires=d['expires'],created=d['created'],purge_after=max(now,d['expires'])+86400,lease_epoch=d.get('lease_epoch',0)+1)
 @staticmethod
 def visible(d):
  out={k:copy.deepcopy(d[k]) for k in ['id','tasks','analyses','status','created','expires','version','plan'] if k in d}|{'completed':len(d.get('analyses',[])),'lease_until':(d.get('lease') or {}).get('until'),'retention':'temporary; original CSV removed after completion, deletion or expiry'}
  for row in out.get('analyses',[]):
   if row.get('data'):
    row['data'].pop('query_view',None);row['data'].pop('query_meta',None)
  return out
 def status(self,jid,token):return self.visible(self.authorized(jid,token)[0])
 def claim(self,jid,token,index,request_id):
  if not isinstance(index,int) or index<0 or not isinstance(request_id,str) or not re.fullmatch(r'[A-Za-z0-9_-]{16,80}',request_id):raise Invalid('Advance requires expected_index and a stable random request_id')
  for _ in range(16):
   d,g=self.authorized(jid,token);done=len(d['analyses'])
   if request_id in d.get('completed_requests',[]) or index<done or d['status'] in ['completed','blocked_capacity']:return None,self.visible(d)
   if index>done:raise Invalid('Expected configuration is not yet available')
   now=self.clock();lease=d.get('lease')
   if lease and lease['until']>now:raise Busy()
   owner=secrets.token_hex(24);epoch=d.get('lease_epoch',0)+1
   lease=dict(owner=owner,epoch=epoch,index=index,request_id=request_id,until=now+self.lease_seconds)
   d.update(status='running',lease=lease,lease_epoch=epoch)
   try:
    self.store.write(jid,d,g);options=copy.deepcopy(d['tasks'][index])
    if options.get('_unified'):options['_prepared']=d['prepared']
    return dict(lease=lease,csv=d['csv'],options=options),None
   except Conflict:continue
  raise Busy()
 def owns(self,d,lease):
  current=d.get('lease') or {}
  return current.get('owner')==lease['owner'] and current.get('epoch')==lease['epoch'] and current.get('index')==lease['index'] and len(d.get('analyses',[]))==lease['index'] and current.get('until',0)>self.clock()
 def renew(self,jid,token,lease):
  for _ in range(8):
   d,g=self.authorized(jid,token)
   if not self.owns(d,lease):return False
   d['lease']['until']=min(d['expires'],self.clock()+self.lease_seconds)
   try:self.store.write(jid,d,g);return True
   except Conflict:continue
  return False
 def publish(self,jid,token,lease,result):
  for _ in range(16):
   d,g=self.authorized(jid,token)
   if lease['request_id'] in d.get('completed_requests',[]):return self.visible(d)
   if not self.owns(d,lease):raise Busy()
   previous=copy.deepcopy(d)
   d['analyses'].append(result);d['completed_requests'].append(lease['request_id']);d['lease']=None
   d['status']='completed' if len(d['analyses'])==len(d['tasks']) else 'paused'
   if d['status']=='completed':
    d.pop('csv',None);d.pop('prepared',None)
   try:self.store.write(jid,d,g);return self.visible(d)
   except Conflict:continue
   except TooLarge:
    previous.update(status='blocked_capacity',lease=None)
    # Retain only the already committed results/input needed for a deliberate
    # smaller resubmission. Do not automatically retry costly computations.
    try:self.store.write(jid,previous,g);return self.visible(previous)
    except Conflict:continue
  raise Busy()
 def advance(self,jid,token,index,request_id,analyze):
  claim,state=self.claim(jid,token,index,request_id)
  if claim is None:return state
  stop=threading.Event();lease=claim['lease']
  def heartbeat():
   while not stop.wait(self.heartbeat_seconds):
    try:
     if not self.renew(jid,token,lease):return
    except (Hidden,Busy,Unavailable,Conflict):return
  thread=None
  if self.heartbeat_seconds>0:thread=threading.Thread(target=heartbeat,daemon=True,name='lcm-job-lease');thread.start()
  try:
   start=time.perf_counter();opts=claim['options']
   try:row=dict(data=analyze(claim['csv'],opts))
   except Exception:
    # Never propagate CSV snippets, private paths or arbitrary exception strings.
    row=dict(error='Analysis could not complete; review input and configuration')
   opts={k:v for k,v in opts.items() if k!='_prepared'}
   row.update(configuration=opts.get('configuration'),species=opts.get('species'),direction=opts.get('direction'),options=opts,ms=(time.perf_counter()-start)*1000)
  finally:
   stop.set()
   if thread:thread.join(timeout=1)
  return self.publish(jid,token,lease,row)
 def delete(self,jid,token):
  for _ in range(16):
   d,g=self.authorized(jid,token)
   try:self.store.write(jid,self.tombstone(d,'deleted'),g);return
   except Conflict:continue
  raise Busy()
 def cleanup(self,limit=100):
  # Administrative / opportunistic sweep. Listing is bounded, never a public API.
  count=0
  for jid in self.store.keys(limit):
   try:
    d,g=self.store.read(jid);now=self.clock()
    if d.get('status') in ['expired','deleted']:
     if now>=d['purge_after']:self.store.delete(jid,g);count+=1
    elif now>=d['expires']:self.store.write(jid,self.tombstone(d,'expired'),g);count+=1
   except (Missing,Conflict):continue
  return count

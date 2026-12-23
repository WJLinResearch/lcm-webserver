"""Generation-conditional stores. GCS preconditions are CAS, not a full lease."""
import json,os,tempfile,fcntl,contextlib,time,datetime
from pathlib import Path

class Conflict(Exception):pass
class Missing(Exception):pass
class Unavailable(Exception):pass
class TooLarge(Exception):pass

def encoded(value):
 data=json.dumps(value,allow_nan=False,separators=(',',':')).encode()
 if len(data)>int(os.getenv('LCM_JOB_MAX_BYTES','33554432')):raise TooLarge('Result storage limit; download completed results and submit fewer configurations')
 return data

class LocalStore:
 """Cross-process local CAS using flock + fsync + replace (never GCS FUSE)."""
 def __init__(self,root):
  self.root=Path(root);self.root.mkdir(parents=True,exist_ok=True,mode=0o700)
 @contextlib.contextmanager
 def locked(self,key):
  p=self.root/(key+'.lock');fd=os.open(p,os.O_CREAT|os.O_RDWR,0o600)
  try:fcntl.flock(fd,fcntl.LOCK_EX);yield
  finally:fcntl.flock(fd,fcntl.LOCK_UN);os.close(fd)
 def _read(self,key):
  try:
   x=json.loads((self.root/(key+'.json')).read_text());return x['value'],x['generation']
  except FileNotFoundError:raise Missing() from None
 def read(self,key):
  with self.locked(key):return self._read(key)
 def write(self,key,value,generation):
  encoded(value)
  with self.locked(key):
   try:_,old=self._read(key)
   except Missing:old=0
   if old!=generation:raise Conflict()
   new=old+1;fd,tmp=tempfile.mkstemp(prefix=key+'.',suffix='.tmp',dir=self.root)
   try:
    os.fchmod(fd,0o600)
    with os.fdopen(fd,'wb') as f:f.write(encoded(dict(value=value,generation=new)));f.flush();os.fsync(f.fileno())
    os.replace(tmp,self.root/(key+'.json'))
   finally:
    if os.path.exists(tmp):os.unlink(tmp)
   return new
 def delete(self,key,generation):
  with self.locked(key):
   _,g=self._read(key)
   if g!=generation:raise Conflict()
   (self.root/(key+'.json')).unlink()
 def keys(self,limit=100):
  # An interrupted local replace can leave a temp file. Remove stale remnants;
  # active writes are short and protected by the per-key flock.
  for p in self.root.glob('*.tmp'):
   if time.time()-p.stat().st_mtime>900:
    key=p.name.split('.')[0]
    with self.locked(key):
     if p.exists() and time.time()-p.stat().st_mtime>900:p.unlink()
  return [p.stem for p in sorted(self.root.glob('*.json'))[:limit]]

class GCSStore:
 """Real google-cloud-storage object API; no shared filesystem locking."""
 def __init__(self,bucket,prefix='jobs/v1/',client=None):
  if client is None:
   from google.cloud import storage
   client=storage.Client()
  self.client=client;self.bucket=client.bucket(bucket);self.prefix=prefix
 def blob(self,key):return self.bucket.blob(self.prefix+key+'.json')
 def read(self,key):
  from google.api_core.exceptions import NotFound,PreconditionFailed,GoogleAPICallError
  for _ in range(8):
   b=self.blob(key)
   try:b.reload(timeout=30);g=int(b.generation)
   except NotFound:raise Missing() from None
   except GoogleAPICallError:raise Unavailable('Job storage unavailable') from None
   try:return json.loads(b.download_as_bytes(if_generation_match=g,timeout=30)),g
   except (PreconditionFailed,NotFound):continue
   except GoogleAPICallError:raise Unavailable('Job storage unavailable') from None
  raise Conflict()
 def write(self,key,value,generation):
  from google.api_core.exceptions import PreconditionFailed,NotFound,GoogleAPICallError
  b=self.blob(key);b.cache_control='no-store'
  # Bucket lifecycle enforces eventual physical cleanup even without traffic.
  # Runtime authorization still denies access at the exact application expiry.
  b.custom_time=datetime.datetime.fromtimestamp(value.get('purge_after',value.get('expires',time.time()+86400)),datetime.timezone.utc)
  # Fresh blob object: never pin an older generation as the write target.
  try:
   b.upload_from_string(encoded(value),content_type='application/json',if_generation_match=generation,timeout=60)
   return int(b.generation)
  except (PreconditionFailed,NotFound):raise Conflict() from None
  except GoogleAPICallError:raise Unavailable('Job storage unavailable') from None
 def delete(self,key,generation):
  from google.api_core.exceptions import PreconditionFailed,NotFound,GoogleAPICallError
  try:self.blob(key).delete(if_generation_match=generation,timeout=30)
  except PreconditionFailed:raise Conflict() from None
  except NotFound:raise Missing() from None
  except GoogleAPICallError:raise Unavailable('Job storage unavailable') from None
 def keys(self,limit=100):
  from google.api_core.exceptions import GoogleAPICallError
  try:return [b.name[len(self.prefix):-5] for b in self.client.list_blobs(self.bucket,prefix=self.prefix,max_results=limit) if b.name.endswith('.json')]
  except GoogleAPICallError:raise Unavailable('Job storage unavailable') from None

def configured_store():
 backend=os.environ.get('LCM_JOB_BACKEND','local')
 if backend=='gcs':
  name=os.environ.get('LCM_JOB_BUCKET')
  if not name:raise RuntimeError('LCM_JOB_BUCKET required for GCS jobs')
  return GCSStore(name)
 if backend=='local':
  if os.environ.get('K_SERVICE') or os.environ.get('LCM_DEPLOYMENT_MODE')=='production':raise RuntimeError('Production requires durable GCS job backend')
  return LocalStore(os.environ.get('LCM_JOB_DIR','/tmp/lcm-private-jobs-v2'))
 raise RuntimeError('Unsupported job backend')

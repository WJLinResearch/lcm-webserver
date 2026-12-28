"""Private, version-bound Atlas ranking cache. Never stores upload results."""
import functools,gzip,hashlib,json,os
from pathlib import Path

class CachedRankings(dict):
 pass

def signature(model):
 context=[{k:m[k] for k in ['id','species','direction','quantification','source_family']} for m in model.metadata]
 return hashlib.sha256(json.dumps(dict(science=model.version,contexts=context,scope='atlas-profile-same-study-479-v1'),sort_keys=True,separators=(',',':')).encode()).hexdigest()

def packed(model,pid,results):
 ids={m['id']:i for i,m in enumerate(model.metadata)}
 return dict(schema=1,signature=signature(model),query_profile_id=pid,results={cid:[[ids[r['reference_id']],r['score'],r['shared_features'],r['status']] for r in d['rows']] for cid,d in results.items()})

def expanded(model,payload):
 if payload.get('schema')!=1 or payload.get('signature')!=signature(model) or payload.get('query_profile_id') not in model.byid:raise ValueError('Atlas ranking cache version mismatch')
 from lcm_v1.core import pc
 meta=model.metadata;out={};qc=model.qc['QC_status'].to_dict();membership={cid:set(ids) for cid,ids in model.mem.items()}
 for cid,values in payload['results'].items():
  if cid not in model.mem:raise ValueError('Invalid cached configuration')
  rows=[];rank=0;minimum=pc.MIN[cid.split('|')[0]];members=membership[cid]
  for i,score,shared,status in values:
   m=meta[i];pid=m['id'];rank+=score is not None
   rows.append(dict(reference_id=pid,profile=m['profile_display'],reference_source_family=m['source_family'],reference_species=m['species'],reference_direction=m['direction'],score=score,shared_features=shared,minimum_features=minimum,status=status,reference_QC=qc[(pid,cid)],primary_reference_eligible=pid in members,rank=rank if score is not None else None))
  out[cid]=dict(rows=rows,scope='Exploratory Atlas480 profile comparison; same-study comparisons are included. This is not an aggregated gene ranking.')
 return out

def object_name(model,pid):return 'atlas-rankings/v1/'+signature(model)+'/'+hashlib.sha256(pid.encode()).hexdigest()+'.json.gz'

def reader(model):
 @functools.lru_cache(maxsize=2)
 def load(pid):
  if pid not in model.byid:raise ValueError('Unknown Atlas profile')
  root=os.environ.get('LCM_RANKING_CACHE_DIR');data=None
  if root:
   path=Path(root)/object_name(model,pid)
   if path.exists():data=path.read_bytes()
  elif os.environ.get('LCM_CATALOG_BUCKET'):
   from google.cloud import storage
   from google.api_core.exceptions import NotFound
   try:data=storage.Client().bucket(os.environ['LCM_CATALOG_BUCKET']).blob(object_name(model,pid)).download_as_bytes(timeout=30)
   except NotFound:return {}
  if data is None:return {}
  payload=json.loads(gzip.decompress(data))
  if payload.get('query_profile_id')!=pid:raise ValueError('Atlas ranking cache query mismatch')
  out=CachedRankings(expanded(model,payload));out.configurations=payload.get('configurations');return out
 return load

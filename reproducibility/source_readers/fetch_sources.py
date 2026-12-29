from pathlib import Path
import json,hashlib,requests,zipfile,io,concurrent.futures,datetime
import argparse
R=Path(__file__).resolve().parents[1];ap=argparse.ArgumentParser();ap.add_argument('--manifest',type=Path,default=R/'SOURCE_DOWNLOAD_MANIFEST.json');ap.add_argument('--output',type=Path,required=True);ap.add_argument('--report',type=Path,required=True);a=ap.parse_args();O=a.output;O.mkdir(parents=True,exist_ok=True)
manifest=json.loads(a.manifest.read_text())
def one(x):
 dest=O/x['file_id']/Path(x['original_path']).name;dest.parent.mkdir(exist_ok=True);report=dict(file_id=x['file_id'],expected_sha256=x['sha256'],profiles=len(x['profiles']),families=x['families'],attempts=[])
 if dest.exists() and hashlib.sha256(dest.read_bytes()).hexdigest()==x['sha256']:return dict(report,status='PASS_FRESH_DOWNLOAD_REUSED',path=str(dest))
 for route in x['routes'][:2]:
  try:
   with requests.get(route['url'],timeout=(10,45),stream=True) as res:
    res.raise_for_status();b=bytearray()
    for block in res.iter_content(1024*256):
     b.extend(block)
     if len(b)>80000000:raise ValueError('80 MB per-source bound exceeded; manual retrieval required')
   b=bytes(b)
   for member in route['members']:
    with zipfile.ZipFile(io.BytesIO(b)) as z:b=z.read(member)
   transport_sha=hashlib.sha256(b).hexdigest()
   if transport_sha!=x['sha256'] and x.get('json_format'):
    obj=json.loads(b);canonical=hashlib.sha256(json.dumps(obj,sort_keys=True,separators=(',',':'),ensure_ascii=False).encode()).hexdigest()
    if canonical==x['json_canonical_sha256']:
     f=x['json_format'];b=(json.dumps(obj,indent=f['indent'],ensure_ascii=f['ensure_ascii'],separators=(',',':') if f.get('compact') else (',',': '))+f['tail']).encode()
   h=hashlib.sha256(b).hexdigest();report['attempts'].append(dict(url=route['url'],members=route['members'],bytes=len(b),transport_sha256=transport_sha,serialization_normalized=transport_sha!=h,actual_sha256=h))
   if h==x['sha256']:dest.write_bytes(b);return dict(report,status='PASS_FRESH_DOWNLOAD',path=str(dest))
  except Exception as e:report['attempts'].append(dict(url=route['url'],error=type(e).__name__+': '+str(e)[:160]))
 return dict(report,status='MANUAL_REQUIRED' if not x['routes'] else 'FETCH_OR_VERSION_UNRESOLVED')
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
 results=[]
 for result in ex.map(one,manifest):
  results.append(result)
  if len(results)%20==0:print({'checked':len(results),'passed':sum(x['status'].startswith('PASS') for x in results)},flush=True)
p=a.report;p.write_text(json.dumps(dict(checked_UTC=datetime.datetime.now(datetime.timezone.utc).isoformat(),results=results),indent=2));print({'complete':len(results),'fresh_pass':sum(x['status'].startswith('PASS') for x in results)},flush=True)

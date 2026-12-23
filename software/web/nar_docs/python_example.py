"""LCM API example; use an authorized URL. No private input is sent automatically."""
import argparse,json,urllib.request
p=argparse.ArgumentParser();p.add_argument('--base',required=True);p.add_argument('--case',choices=['cers2','decr2'],default='cers2');a=p.parse_args();base=a.base.rstrip('/')
def get(path):
 with urllib.request.urlopen(base+path) as r:return json.load(r)
print(get('/api/health'));ex=get('/api/example?case='+a.case)
req=urllib.request.Request(base+'/api/analyze',data=json.dumps({'csv':ex['csv'],'options':ex['options']}).encode(),headers={'Content-Type':'application/json'},method='POST')
with urllib.request.urlopen(req) as r:result=json.load(r)
print(json.dumps({'version':result['version'],'QC':result['QC'],'rankings':result['rankings']},indent=2))

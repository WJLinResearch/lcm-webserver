"""Private local input/Explore acceptance app; research rankings stay gated."""
import collections
import gzip
import json
import os
from pathlib import Path
from types import SimpleNamespace
import csv
from flask import Flask,jsonify,request
from lcm_v1.core import pc,make_view
from lcm_v1.runtime.canonical_annotations import PARSER_VERSION,TAXONOMY_VERSION,CONTRACT_VERSION
from upload_design_api import register_upload_design
from advanced_api import register_advanced

app=Flask(__name__);app.config['MAX_CONTENT_LENGTH']=12*1024*1024
root=Path(os.environ.get('LCM_ACCEPTANCE_ROOT',Path(__file__).resolve().parents[2]))
manifest_path=root/'tables/ACCEPTANCE_PREPARATION_MANIFEST.csv'
records=[];metadata=[]
if manifest_path.is_file():
 csv.field_size_limit(100000000)
 for row in csv.DictReader(manifest_path.open()):
  path=Path(row['path'])
  # Host absolute paths are resolved against the read-only mounted task root.
  if not path.exists():path=root/'data/acceptance_preparation'/path.parent.name/path.name
  saved=json.load(gzip.open(path,'rt'));profile=pc.pio.decode(saved['profile']);pid=row['profile_id'];source=row['source_family']
  records.append(dict(id=pid,source=source,profile=profile))
  view=make_view(profile,'S1');classes={pc.properties(k)['class'] for k in (view or {}).get('keys',[])}|set(profile.get('class_quantities',{}))|{a['cls'] for a in profile.get('mol_meta',{}).values()}
  metadata.append(dict(id=pid,gene=str(profile.get('target','unknown')).split('|')[-1],target=str(profile.get('target','unknown')),
          species=str(profile.get('taxid','unknown')),source_family=source,context=profile.get('context',''),QC_status='NOT RUN',
          DOI=profile.get('DOI',''),lipid_classes=sorted(classes),candidate_preparation_only=True))
  pc.ns['NATIVE_CACHE'].clear()
model=SimpleNamespace(records=records,byid={r['id']:r for r in records},metadata=metadata,mem={c:[] for c in pc.CIDS})
register_upload_design(app,model);register_advanced(app,model)

@app.before_request
def sealed_analysis_routes():
 if request.path in ('/api/analyze','/api/gene','/api/compatibility'):
  return jsonify(status='BLOCKED',reason='Scientific catalog/QC/reference acceptance required; this service prepares inputs only'),409

@app.get('/api/health')
def health():return jsonify(status='input_acceptance_candidate',profiles=len(records),parser_version=PARSER_VERSION,taxonomy_version=TAXONOMY_VERSION,
                    annotation_contract=CONTRACT_VERSION,QC_executed=False,ranking_executed=False,production_deployed=False)

@app.get('/')
def home():
 return '''<!doctype html><html lang="zh-Hant"><meta charset="utf-8"><title>LCM Input Acceptance</title>
 <style>body{font:17px system-ui;max-width:900px;margin:36px auto;padding:20px;color:#17313e}textarea{width:100%;height:180px}button{padding:12px;margin:16px 0;background:#155e75;color:white;border:0;border-radius:6px}table{border-collapse:collapse;width:100%}td,th{padding:10px;border-bottom:1px solid #ddd;text-align:left}small{color:#47626c}</style>
 <h1>LCM 脂質名稱與輸入驗收</h1><p>開發候選。此頁只驗證名稱與 input preparation；科學 QC 與排名尚未執行。</p>
 <label for="csv">Lipid CSV</label><textarea id="csv">lipid,log2FC
PC(34:1),1
CL 72:8,-0.5
SM 16:0,0.7</textarea><button id="validate">驗證脂質名稱</button>
 <p id="summary" aria-live="polite"></p><table><thead><tr><th>Original</th><th>Canonical</th><th>Class</th><th>Status</th></tr></thead><tbody id="rows"></tbody></table>
 <small>保留原始名稱；不推測缺少的 fatty-acyl chains、LCB 或 oxygen。</small>
 <script>document.getElementById('validate').onclick=async()=>{const r=await fetch('/api/input-preflight',{method:'POST',headers:{'Content-Type':'application/json'},body:JSON.stringify({csv:document.getElementById('csv').value,options:{input_mode:'log2FC'}})});const d=await r.json();document.getElementById('summary').textContent=r.ok?`Input ${d.input_rows} rows; retained ${d.eligible_before_pool_check}`:d.error;const body=document.getElementById('rows');body.replaceChildren();for(const x of d.rows||[]){let tr=document.createElement('tr');for(const value of [x.original,x.canonical||'—',x.lipid_class,x.name_status]){let td=document.createElement('td');td.textContent=value;tr.append(td)}body.append(tr)}};</script></html>'''

@app.errorhandler(Exception)
def error(e):return jsonify(error=str(e),exception=type(e).__name__),400

@app.after_request
def privacy(r):r.headers['Cache-Control']='no-store';r.headers['X-Content-Type-Options']='nosniff';return r

if __name__=='__main__':app.run(host='0.0.0.0',port=int(os.environ.get('PORT','8838')),debug=False)

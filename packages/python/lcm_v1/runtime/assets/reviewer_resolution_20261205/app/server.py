"""Local-only integrated LCM interface; frozen inference, explicit evidence routes."""
from pathlib import Path
import argparse,sys,json,uuid,threading,os
from flask import Flask,request,jsonify,send_file,Response
from integrated_engine import *
app=Flask(__name__);app.config['MAX_CONTENT_LENGTH']=12*1024*1024
MODEL=IntegratedLCM([r for r in load(os.environ['LCM_LIBRARY'])['records'] if r['admission']['Extended']] if os.environ.get('LCM_LIBRARY') else None);CACHE={};LOCK=threading.Lock();EXAMPLES=ROOT/'examples'
ENGINE_SHA=hashlib.sha256((Path(__file__).parent/'integrated_engine.py').read_bytes()).hexdigest()
@app.get('/')
def index():return (Path(__file__).parent/'index.html').read_text()
@app.get('/api/info')
def info():return jsonify(version='9a3114f + reviewer-resolution validation',loaded_engine_sha256=ENGINE_SHA,historical_methods='unchanged frozen Species/Matched/FixedRRF',references={k:sum(r['admission'].get(k,False) for r in MODEL.records) for k in ['Full','Extended','Core']},full_available=MODEL.full_available,disease_profiles=sum(r['layer']=='disease' for r in MODEL.records),local_only=True,examples=[dict(id=p.stem,**json.loads(p.read_text())) for p in sorted(EXAMPLES.glob('*.json'))])
@app.get('/examples/<name>')
def example(name):
 p=EXAMPLES/Path(name).name
 if not p.exists():return jsonify(error='Unknown example'),404
 return send_file(p,as_attachment=True)
@app.post('/api/analyze')
def analyze():
 try:
  opts=json.loads(request.form.get('options','{}'))
  if 'file' not in request.files:raise ValueError('Upload a CSV file')
  content=request.files['file'].read();df=read_csv_input(content);q,mapping=parse_uploaded(df,opts)
  with LOCK:res=MODEL.analyze(q,opts,mapping)
  token=uuid.uuid4().hex;CACHE[token]=res
  while len(CACHE)>8:CACHE.pop(next(iter(CACHE)))
  show=['positive','inverse','all_rankings','profiles','paired_features','mapping','structural_evidence','biological_evidence','comparison_eligibility','four_view_rankings','query_carrier_remodeling','paired_carrier_remodeling']
  return jsonify(token=token,audit=res['audit'],tables={k:clean(res['tables'][k]) for k in show})
 except ValueError as e:return jsonify(error=str(e)),400
 except Exception as e:
  app.logger.exception('Analysis error');return jsonify(error='Analysis failed: '+str(e)),500
@app.get('/api/export/<token>')
def export(token):
 if token not in CACHE:return jsonify(error='Result expired; rerun input'),404
 return Response(result_zip(CACHE[token]),mimetype='application/zip',headers={'Content-Disposition':'attachment; filename="LCM_results.zip"'})
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--port',type=int,default=8516);a=p.parse_args();app.run(host='127.0.0.1',port=a.port,threaded=True,debug=False)

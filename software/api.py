from pathlib import Path
import sys,os,json,collections,io,csv
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'packages/python'))
from lcm_v1 import LCM
from lcm_v1.core import pc,compare_profiles
from lcm_v1.qc_reporting import QCInputError
from flask import Flask,request,jsonify,send_from_directory,Response
from werkzeug.exceptions import HTTPException
from catalog_bootstrap import prepare_catalog
prepare_catalog()
model=LCM()
from presentation import enrich_model
presentation=enrich_model(model)
app=Flask(__name__);app.config['MAX_CONTENT_LENGTH']=12*1024*1024
WEB=Path(__file__).parent/'web'
def counts(rows,key):return dict(collections.Counter(str(r.get(key,'Unknown')) for r in rows))
def summary(rows):
 classes=collections.Counter(c for r in rows for c in r['lipid_classes'])
 return dict(profiles=len(rows),targets=len({r['target'] for r in rows if r['single_gene_identity']}),gene_labels=len({r['gene'] for r in rows if r['single_gene_identity']}),sources=len({r['source_family'] for r in rows}),QC=counts(rows,'QC_status'),species=counts(rows,'species'),perturbations=counts(rows,'perturbation_group'),contexts=counts(rows,'context'),lipid_classes=dict(classes),class_denominator='Number of profiles containing the class;classes overlap',source_families=counts(rows,'source_family'))
@app.get('/')
def home():return send_from_directory(WEB,'index.html')
@app.get('/<path:name>')
def static_asset(name):
 if name not in ['style.css','release.css','release.mjs','csv.mjs','ATTRIBUTION.md','advanced.mjs','advanced.css','usability.mjs','usability.css','qc-display.mjs','upload-design.mjs','home-charts.mjs','results-view.mjs','results-view.css']:return jsonify(error='Asset not exposed'),404
 return send_from_directory(WEB,name)
@app.get('/api/health')
def health():return jsonify(status='private release candidate',version=model.version,storage='request memory for synchronous API;private temporary resumable jobs',job_retention_seconds=int(os.environ.get('LCM_JOB_TTL_SECONDS','86400')),upload_limit_bytes=app.config['MAX_CONTENT_LENGTH'])
@app.get('/api/summary')
def summ():return jsonify(**summary(model.metadata),version=model.version,reference_layers={m:len(model.membership('S1|abundance',m)) for m in ['formal','strict','exploratory']},configurations=[dict(id=c,label=pc.label(pc.CIDS.index(c)),reference_profiles=len(ids)) for c,ids in model.mem.items()])
@app.get('/api/metadata')
def metadata():return jsonify(profiles=model.metadata,version=model.version)
@app.get('/api/profile')
def profile():
 d=model.profile(request.args.get('id'),request.args.get('configuration','S1|abundance'));d['metadata'].update(next(m for m in model.metadata if m['id']==request.args.get('id')));return jsonify(d)
@app.get('/api/presentation')
def presentation_data():return jsonify(presentation)
@app.get('/api/validation')
def validation():
 return jsonify(pc.clean(json.load(open(Path(__file__).with_name('validation_summary.json')))))
@app.get('/api/example')
def example():
 import numpy as np,pandas as pd
 keys=[f'PC {c}:{d}' for c in range(28,44,2) for d in range(1,5)];rng=np.random.default_rng(20261220);base=np.linspace(100,300,len(keys));effects=np.sin(np.arange(len(keys))*.7)*.8
 mode=request.args.get('mode','log2FC')
 if mode=='samples':
  z=np.r_[np.tile(np.log2(base)+effects,(3,1))+rng.normal(0,.03,(3,len(keys))),np.tile(np.log2(base),(3,1))+rng.normal(0,.03,(3,len(keys)))];df=pd.DataFrame(np.exp2(z).T,columns=['T1','T2','T3','C1','C2','C3']);df.insert(0,'lipid',keys)
  meta=[dict(sample_id=k,group='treatment' if k.startswith('T') else 'control',biological_unit=k) for k in df.columns[1:]];opts=dict(treatments=['T1','T2','T3'],controls=['C1','C2','C3'],sample_metadata=meta)
 else:df=pd.DataFrame(dict(lipid=keys,**({'fold_change':np.exp2(effects)} if mode=='ratio' else {'log2FC':effects})));opts={}
 return jsonify(csv=df.to_csv(index=False),options=opts,synthetic_example=True,not_validation_data=True)
@app.get('/api/membership')
def membership():return jsonify(version=model.version,configurations=model.mem)
@app.post('/api/analyze')
def analyze():
 data=request.get_json();
 if not isinstance(data,dict):raise ValueError('JSON object required')
 result=model.analyze(data.get('csv',''),data.get('options',{}))
 # Citation repair is presentation-only; preserve all engine scores and eligibility.
 for pair in result.get('pairs',[]):
  source=presentation['sources'].get(pair.get('source_family'),{})
  if not pair.get('DOI') and source.get('DOIs'):pair['DOI']=source['DOIs'][0]
  pair['source_links']=source.get('urls',[])
 return jsonify(result)
@app.post('/api/compare')
def comparison():
 data=request.get_json();ids=data.get('ids',[]);config=data.get('configuration','S1|abundance')
 if not 2<=len(ids)<=4 or len(set(ids))!=len(ids):raise ValueError('Choose2–4distinctprofiles')
 if config not in model.mem:raise ValueError('Unknown configuration')
 rows=[]
 for i,a in enumerate(ids):
  for b in ids[i+1:]:
   aa=model.byid.get(a);bb=model.byid.get(b)
   if not aa or not bb:raise ValueError('Unknown profile')
   da=next(x for x in model.metadata if x['id']==a);db=next(x for x in model.metadata if x['id']==b);compat=da['quantification']==db['quantification'] and da['species']==db['species'] and da['direction']==db['direction']
   if not compat:rows.append(dict(left=a,right=b,score=None,status='Incompatible species,direction orquantification;not treated asequivalent',features=[]));continue
   d=compare_profiles(aa['profile'],bb['profile'],config);f=d['features'];valid=[x for x in f if x['query_response']!=0 and x['reference_response']!=0];d['directional_agreement']=sum(x['query_response']*x['reference_response']>0 for x in valid)/len(valid) if valid else None;rows.append(dict(left=a,right=b,**d,QC=[da['QC_status'],db['QC_status']],context=[da['context'],db['context']],context_warning='Different recorded context;descriptivecomparisononly' if da['context']!=db['context'] else 'Same recorded context'))
 return jsonify(pc.clean(dict(configuration=config,pairs=rows,missing_value_policy='Missingfeatures absent,not zero-filled',privacy='Privatecontrollednumericviews;not a publicdatarelease')))
@app.errorhandler(Exception)
def error(e):
 if isinstance(e,HTTPException):return jsonify(error=e.description),e.code
 if isinstance(e,QCInputError):return jsonify(error=str(e),reason_code=e.reason_code),400
 if isinstance(e,(ValueError,KeyError,AssertionError)):return jsonify(error=str(e)),400
 # Never expose input data,privatepaths orstacktrace to clients.
 return jsonify(error='Analysis could not complete;reviewinputandconfiguration'),500
@app.after_request
def privacy(response):
 response.headers['Cache-Control']='no-store';response.headers['X-Content-Type-Options']='nosniff';response.headers['Referrer-Policy']='no-referrer';return response
from legacy_api import register_legacy
from advanced_api import register_advanced
from security import configure_security
register_legacy(app,model);register_advanced(app,model);configure_security(app,model)
from nar_compliance import register_nar
register_nar(app,model)
from jobs import register_jobs
register_jobs(app,model,presentation)
from upload_design_api import register_upload_design
register_upload_design(app,model)
if __name__=='__main__':app.run(host='127.0.0.1',port=int(os.environ.get('LCM_PORT','8778')),debug=False,threaded=False)

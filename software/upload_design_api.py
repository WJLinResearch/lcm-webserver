"""Preflight is the complete formal upload preparation; no alternate rules."""
import collections,hashlib,json
from flask import request,jsonify
from lcm_v1.core import LCM,pc,make_view,request_scoped
from lcm_v1.runtime.canonical_annotations import CONTRACT_VERSION,PARSER_VERSION,TAXONOMY_VERSION

def register_upload_design(app,model):
 @app.post('/api/prepare-input')
 @request_scoped
 def prepared_input():
  body=request.get_json();q,mapping,verified=LCM.parse(None,body.get('csv',''),body.get('options',{}))
  return jsonify(dict(prepared_input=pc.pio.encode(q),mapping=pc.clean(mapping.to_dict('records')),biological_design_verified=verified,
                      parser_version=PARSER_VERSION,taxonomy_version=TAXONOMY_VERSION,annotation_contract=CONTRACT_VERSION,
                      QC_executed=False,ranking_executed=False))
 @app.post('/api/input-preflight')
 @request_scoped
 def preflight():
  body=request.get_json();opts=body.get('options',{});text=body.get('csv','')
  q,mapping,verified=LCM.parse(None,text,{**opts,'_allow_empty_preparation':True})
  feature_hashes={};feature_counts={}
  for base,mode in pc.CONFIGS:
   if mode=='matched':continue
   feature=pc.clean(make_view(q,base,mode))
   feature_counts[base+'|'+mode]=len((feature or {}).get('keys',[]))
   feature_hashes[base+'|'+mode]=hashlib.sha256(json.dumps(feature,sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()
  rows=mapping.to_dict('records')
  for row in rows:
   row.update(name_note=row['reason_code'],name_status={'recognized':'as supplied','normalized':'standardized'}.get(row['name_status'],row['name_status']))
  payload=pc.clean(dict(options=opts,csv_sha256=hashlib.sha256(text.encode()).hexdigest(),rows=rows,contract=CONTRACT_VERSION))
  binding=hashlib.sha256(json.dumps(payload,sort_keys=True,separators=(',',':')).encode()).hexdigest()
  # The measurement contract records actual exclusions; UI never guesses pools.
  conflicts=[]
  for row in rows:
   if any(w in row['reason'].lower() for w in ['conflict','duplicate','no justified parent']):
    conflicts.append(dict(parent=row['parent'],input_rows=[row['input_row']],reason=row['reason']))
    row['conflicting_pool']=True
  return jsonify(pc.clean(dict(rows=rows,fingerprint_preparation_hashes=feature_hashes,fingerprint_feature_counts=feature_counts,name_counts=dict(collections.Counter(r['name_status'] for r in rows)),parser='pygoslin '+PARSER_VERSION,contract=CONTRACT_VERSION,taxonomy_version=TAXONOMY_VERSION,normalization_applied=True,input_rows=len(rows),eligible_before_pool_check=sum(r['status']=='retained' for r in rows),rows_in_conflicting_pools=sum(bool(r.get('conflicting_pool')) for r in rows),conflicts=conflicts,preparation_hash=binding,policy='Canonical names are adopted automatically. Original input and values retained; groupwise observed60 and measurement contract shared with analysis.',scientific_engine_unchanged=False,feature_eligibility_counts={k:sum(bool(r['canonical_annotation']['eligibility_by_fingerprint'][k]) for r in rows) for k in ['lipid_class','species','molecular_species','sum_composition','individual_acyl_chains']})))

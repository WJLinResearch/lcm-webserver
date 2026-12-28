"""Atlas UI adapters: reuse native catalog profiles and the frozen ranking engine.

No lipid-name preparation, new score, new QC procedure or alternate RRF.
"""
import pandas as pd
import json
from pathlib import Path
from lcm_v1.core import LCM,pc,request_scoped

class CatalogQuery:
 analyze=LCM.analyze
 compatibility=LCM.compatibility
 def __init__(self,model,profile_id):
  if profile_id not in model.byid:raise ValueError('Choose an existing Atlas profile')
  self.model=model;self.profile_id=profile_id
 def __getattr__(self,key):return getattr(self.model,key)
 def parse(self,text,options):
  # The catalog already contains the accepted, prepared profile. False prevents
  # an upload-QC rerun; the saved per-configuration Atlas QC is attached below.
  return self.model.byid[self.profile_id]['profile'],pd.DataFrame(columns=['status','original','reason']),False

def saved_qc(model,pid,cid):
 row=model.qc.loc[(pid,cid)].to_dict()
 return dict(status=row['QC_status'],reason=str(row.get('QC_reason') or 'Saved configuration-specific Atlas QC'),origin='saved_catalog_QC',configuration=cid)

@request_scoped
def native_analysis(app,model,options):
 opts=dict(options);pid=opts.pop('atlas_query_id',None)
 adapter=CatalogQuery(model,pid);meta=next(m for m in model.metadata if m['id']==pid)
 mode=opts.get('analysis_mode','manual');cid=opts.get('configuration','S1|abundance')
 if mode=='manual' and opts.get('reference_mode','atlas')=='atlas':
  # Preserve the original 479-profile scope, context filters, same-study matches
  # and original profile-rank order; never aggregate genes in this scope.
  result=dict(app.extensions['lcm_atlas_profile_ranking'](pid,cid));result.pop('scope',None)
  return pc.clean(dict(**result,configuration=cid,ranking_unit='profile',reference_mode='atlas',
   reference_profiles=len(result['rows']),QC=saved_qc(model,pid,cid),version=model.version,
   query_profile_id=pid,scope='atlas_profile_comparison',rankings=[],pairs=[],
   warnings=['Descriptive Atlas profile comparison; same-study profiles remain included.'],
   recognized_lipids=meta['features'],mapping=[],coverage_diagnostics=dict(group_membership_unequal=pid in json.loads(Path(__file__).with_name('reference_overview.json').read_text())['coverage_warning_profiles'])))
 # Formal gene ranking keeps species/direction/source-family exclusion and calls
 # exactly the existing LCM.analyze / analyze_multi implementation.
 opts.update(species=meta['species'],direction=meta['direction'])
 result=adapter.analyze('',opts)
 if result.get('configuration_results') is not None:
  for config,row in result['configuration_results'].items():row['QC']=saved_qc(model,pid,config)
 else:
  result['QC']=saved_qc(model,pid,cid)
  result['warnings']=[w for w in result.get('warnings',[]) if not w.startswith('Biological QC ')]
  if result['QC']['status']!='passed':result['warnings'].append('Biological QC '+result['QC']['status']+': '+result['QC']['reason'])
 result.update(query_profile_id=pid,query_source=meta['source_family'],scope='formal_reference_gene_ranking',recognized_lipids=meta['features'])
 return result

def register_atlas_summary(app,model):
 from flask import request,jsonify
 @app.post('/api/atlas-compatibility')
 def atlas_compatibility():
  d=request.get_json();pid=d.get('profile_id');opts=d.get('options') or {};adapter=CatalogQuery(model,pid)
  out=adapter.compatibility('',opts);out['query_profile_id']=pid
  return jsonify(pc.clean(out))

"""Atlas exploration and input-compatibility endpoints;no rawsamplematrix exports."""
from flask import request,jsonify
import collections,functools,math
import numpy as np
from lcm_v1.core import pc,make_view,compare_profiles
from lcm_v1.runtime.canonical_annotations import parse_lipid_name

def register_advanced(app,model):
 @app.post('/api/compatibility')
 def compatibility():
  d=request.get_json();return jsonify(model.compatibility(d.get('csv',''),d.get('options',{})))
 @app.post('/api/heatmap')
 def heatmap():
  d=request.get_json();ids=d.get('ids',[]);c=d.get('configuration','S1|abundance');panel=d.get('panel','union')
  if not 2<=len(ids)<=12 or len(set(ids))!=len(ids) or any(i not in model.byid for i in ids):raise ValueError('Choose 2–12 distinct profiles.')
  if c not in model.mem or panel not in ['union','intersection']:raise ValueError('Unsupported configuration or panel')
  if int(d.get('offset',0))!=0 or not 1<=int(d.get('limit',20))<=80:raise ValueError('Public heatmaps show at most 80 selected features; bulk reference export is unavailable')
  if c.endswith('|matched'):raise ValueError('Shared-panel Percentage (%) is pair-specific. Use a pair comparison instead of a multi-profile heatmap.')
  views=[make_view(model.byid[i]['profile'],*c.split('|')) for i in ids];sets=[set(v['keys']) if v else set() for v in views];keys=sorted(set.union(*sets) if panel=='union' else set.intersection(*sets));values=[]
  for k in keys:values.append([float(v['e'][v['keys'].index(k)]) if v and k in v['keys'] and np.isfinite(v['e'][v['keys'].index(k)]) else None for v in views])
  order=sorted(range(len(keys)),key=lambda j:max([abs(x) for x in values[j] if x is not None] or [0]),reverse=True);limit=min(max(int(d.get('limit',20)),1),80);offset=0;selected=order[offset:offset+limit];return jsonify(pc.clean(dict(profiles=[next(m for m in model.metadata if m['id']==i) for i in ids],lipids=[keys[j] for j in selected],values=[values[j] for j in selected],total_features=len(keys),offset=offset,configuration=c,panel=panel,missing_value=None,zero_value=0,scope='Response patterns across profiles; comparisons across species or contexts are descriptive. This is not a gene score. Missing values are not imputed.',raw_sample_matrix_exposed=False)))
 @app.get('/api/gene')
 def gene():
  gene=request.args.get('gene','').strip().upper();rows=[x for x in model.metadata if x['gene'].upper()==gene];c=request.args.get('configuration','S1|abundance');pairs=[]
  if c not in model.mem:raise ValueError('Unknown configuration')
  # Genelevelsummarypreserves allprofiles;pair-scoring is bounded by selectedsource/context.
  selected=rows[:30]
  for j,a in enumerate(selected):
   for b in selected[j+1:]:
    compatible=a['species']==b['species'] and a['direction']==b['direction'] and a['quantification']==b['quantification']
    if not compatible:pairs.append(dict(left=a['id'],right=b['id'],score=None,shared=0,status='incompatible_context'));continue
    p=compare_profiles(model.byid[a['id']]['profile'],model.byid[b['id']]['profile'],c);pairs.append(dict(left=a['id'],right=b['id'],score=p['score'],shared=p['shared'],status=p['status'],same_source=a['source_family']==b['source_family'],context_warning=a['context']!=b['context']))
  return jsonify(pc.clean(dict(gene=gene,profiles=rows,profile_count=len(rows),species=sorted({r['species'] for r in rows}),sources=len({r['source_family'] for r in rows}),QC=dict(collections.Counter(r['QC_status'] for r in rows)),pairs=pairs,pair_profile_limit=30,pair_profiles=len(selected),all_profiles_retained=True,interpretation='Repeated profiles from one study family are not independent studies. Comparisons across contexts are descriptive')))
 @functools.lru_cache(maxsize=1)
 def lipid_rows():
  rows=[]
  for r in model.records:
   v=make_view(r['profile'],'S1','abundance')
   if not v:continue
   mm=next(m for m in model.metadata if m['id']==r['id'])
   for k,x in zip(v['keys'],v['e']):
    if np.isfinite(x):rows.append(dict(profile_id=r['id'],gene=mm['gene'],target=mm['target'],species=mm['species'],source_family=mm['source_family'],context=mm['context'],QC_status=mm['QC_status'],lipid=k,lipid_class=pc.properties(k)['class'],response=float(x),direction='up' if x>0 else 'down' if x<0 else 'zero',DOI=mm['DOI']))
  return rows
 @app.get('/api/lipid-options')
 def lipid_options():
  term=request.args.get('query','').strip().lower();names=sorted({r['lipid'] for r in lipid_rows() if term in r['lipid'].lower()});return jsonify(names=names[:40])
 @app.get('/api/lipids')
 def lipids():
  term=request.args.get('lipid','').strip();direction=request.args.get('direction','');tax=request.args.get('species','');qc=request.args.get('QC','');start=max(int(request.args.get('offset',0)),0);limit=min(max(int(request.args.get('limit',100)),1),500)
  if not term:raise ValueError('Enter a lipid class or exact lipid species.')
  if start>=200 or limit>100:raise ValueError('The public lipid overview is limited to 200 observations; bulk reference export is unavailable')
  annotation=parse_lipid_name(term)
  identities={term.lower()}
  if annotation.get('species_key'):identities.add(annotation['species_key'].lower())
  class_query=term.lower() in {x['lipid_class'].lower() for x in lipid_rows()} or not annotation.get('species_key')
  class_terms={term.lower()}
  if class_query and annotation['lipid_class']!='unknown':class_terms.add(annotation['lipid_class'].lower())
  def matches(x):return (class_query and x['lipid_class'].lower() in class_terms or x['lipid'].lower() in identities or (' ' in term and term.lower() in x['lipid'].lower())) and (not direction or x['direction']==direction) and (not tax or x['species']==tax) and (not qc or x['QC_status']==qc)
  rows=[r for r in lipid_rows() if matches(r)];rows.sort(key=lambda x:abs(x['response']),reverse=True);genes=collections.defaultdict(list)
  for x in rows:genes[x['target']].append(x)
  summary=[dict(target=g,profiles=len({x['profile_id'] for x in xx}),sources=len({x['source_family'] for x in xx}),up=sum(x['response']>0 for x in xx),down=sum(x['response']<0 for x in xx),zero=sum(x['response']==0 for x in xx),maximum_absolute_response=max(abs(x['response']) for x in xx)) for g,xx in genes.items()]
  return jsonify(dict(query=term,total_observations=len(rows),profiles=len({x['profile_id'] for x in rows}),genes=len(genes),source_families=len({x['source_family'] for x in rows}),rows=rows[start:min(start+limit,200)],gene_summary=summary,offset=start,limit=limit,public_view_limit=200,available_rows=min(len(rows),200),configuration='S1|abundance',interpretation='Recorded lipid responses are descriptive associations. Review study independence, context and QC before interpretation',raw_sample_matrix_exposed=False))

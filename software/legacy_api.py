"""Preserved LCM interface adapters. Never serve sample-level or catalog files."""
from pathlib import Path
import json,functools,hashlib,collections
import numpy as np
from flask import request,jsonify,send_from_directory
from lcm_v1.core import pc,make_view,compare_profiles
ROOT=Path(__file__).resolve().parent

def register_legacy(app,model):
 presentation=json.loads((ROOT/'presentation_metadata.json').read_text())
 display_overview=json.loads((ROOT/'reference_overview.json').read_text());coverage_profiles=set(display_overview['coverage_warning_profiles'])
 web=ROOT/'classic';species={k:v['label'] for k,v in presentation['species'].items()};byid=model.byid;meta={r['id']:r for r in model.metadata}
 def profile_info(r):
  m=meta[r['id']];o=r['profile'];return dict(id=r['id'],source=r['source'],target=m['target'],layer=r.get('layer','genetic'),context=m['context_display'],results='server-managed/'+hashlib.sha256(r['id'].encode()).hexdigest()[:20],unit=str(o.get('unit','source-defined')),quantification=m['quantification'],summary_only=bool(o.get('summary_only')),names='',comparison_title=m['display_name']+' perturbation · '+species.get(m['species'],m['species']),comparison_subtitle=m['context_display'] if m['context_known'] else '',comparison_label=m['profile_display'],target_display=m['display_name']+' · '+species.get(m['species'],m['species']),gene_display=m['display_name'],sample_species=species.get(m['species'],m['species']),contrast=m['perturbation'],details={'Species':species.get(m['species'],m['species']),'Model / tissue':m['context_display'] if m['context_known'] else 'Not reported in available source metadata','Perturbation':m['perturbation_display'],'QC':m['QC_status'],'Source quantification':m['quantification'],'Measured features':m['features']},provenance={'Original profile ID':r['id'],'Source family ID':r['source']},source_urls=m.get('source_links',[]),metadata_warning='QC: '+({'passed':'passed','failed':'not met','unknown':'unknown'}.get(m['QC_status'],m['QC_status']))+'. Sample independence must be assessed from the source study. Profile comparisons are exploratory.'+(' Observed lipid membership differs between groups; Amount and percentages may reflect coverage changes.' if r['id'] in coverage_profiles else ''))
 profiles=[profile_info(r) for r in model.records];infos={r['id']:r for r in profiles}
 families=[]
 for sid in sorted({r['source'] for r in model.records}):
  pp=[p for p in profiles if p['source']==sid];urls=list(dict.fromkeys(u for p in pp for u in p['source_urls']));study=presentation['sources'][sid];families.append(dict(sourceId=sid,name=study['name'],legacy_name=sid,article_title=study['title'],short_citation=study['short_citation'],journal=study['journal'],bibliographic_status=study['bibliographic_status'],article_dois=study['DOIs'],accessions=study['accessions'],sourceLinks=urls,experimentalProfiles=len(pp),targets=sorted({p['target'] for p in pp}),type='experimental',source_urls=urls))
 overview=dict(experimentalProfiles=len(profiles),geneticTargets=len({p['target'] for p in model.metadata if p['single_gene_identity']}),experimentalSources=len(families),geneticProfiles=sum(r.get('layer')!='drug' for r in model.records),compoundProfiles=sum(r.get('layer')=='drug' for r in model.records),organisms=[dict(name=species.get(k,'Taxon '+k),scientificName='',profiles=sum(p['species']==k for p in model.metadata),geneticTargets=len({p['target'] for p in model.metadata if p['species']==k and p['single_gene_identity']})) for k in sorted({p['species'] for p in model.metadata})])
 def clean(v):return pc.clean(v)
 def aliases(c):
  base,mode=c.split('|');return ('chain:'+base if base not in ['S1','S2','C1'] else base)+'|'+mode
 availability={};source_avail={}
 for p in profiles:
  pp={aliases(c):1 for c in model.mem if display_overview['configurations'][c]['profiles'][p['id']][4]};availability[p['id']]=pp
  for c in pp:source_avail.setdefault(p['source'],{})[c]=source_avail.setdefault(p['source'],{}).get(c,0)+1
 virtual={
  'backend.json':dict(mode='server',base_url='/api/legacy'),
  'explorer-results/index.json':dict(atlas_sha256=model.version['atlas_sha256'],engine_sha256=model.version.get('engine_sha256','frozen'),profiles=profiles,scope=f'Descriptive Atlas{len(model.records)};Standard S1 reference{len(model.membership())}'),
  'explorer-results/study-availability.json.gz':dict(atlas_sha256=model.version['atlas_sha256'],chain_version='chain-composition-3',criteria='Technical feature support;pair eligibility checked on demand',profiles=availability,sources=source_avail),
  'comparison-metadata.json':dict(version=model.version['version'],atlas_sha256=model.version['atlas_sha256'],sources={p['sourceId']:p for p in families},profiles=infos),
  'datasets.json':dict(overview=overview,sources=families)}
 @app.get('/classic/')
 def classic_home():
  from flask import Response
  html=(web/'index.html').read_text()
  for old,new in [('Standard205','Standard '+str(len(model.membership('S1|abundance','formal')))),('Strict169','Strict '+str(len(model.membership('S1|abundance','strict')))),('Exploratory353','Exploratory '+str(len(model.membership('S1|abundance','exploratory')))),('versioned205 reference','versioned '+str(len(model.membership()))+' reference')]:html=html.replace(old,new)
  return Response(html,mimetype='text/html')
 @app.get('/classic/<path:name>')
 def classic_file(name):
  if name=='CHAIN_COMPOSITION.md':
   from documentation import chain_document
   return chain_document()
  if name in virtual:return jsonify(clean(virtual[name]))
  allowed={p.name for p in web.iterdir() if p.is_file() and p.suffix.lower() in ['.html','.js','.mjs','.css','.md','.csv']};allowed|={'results.json','cers2-rankings.json','cers2-detail-rankings.json'}
  if name not in allowed:return jsonify(error='Raw/sample reference assets are not exposed'),404
  return send_from_directory(web,name)
 @app.get('/api/legacy/health')
 def legacy_health():return jsonify(api_version=1,atlas_profiles=len(model.records),reference_profiles=len(model.membership()),atlas_sha256=model.version['atlas_sha256'],version=model.version,scope='Standard reference; exploratory atlas comparisons')
 def opts(o):
  x=dict(o or {});x['input_mode']=x.get('input_mode',x.get('mode','log2FC'));x['configuration']=(x.get('chain_config') or x.get('fingerprint','S1'))+'|'+x.get('similarity_mode','abundance') if 'configuration' not in x else x['configuration'];return x
 def aggregate(o,base):return make_view(o,base,'abundance')
 def detail(q,r,configuration):
  base,mode=configuration.split('|');amount_base='C1' if base=='C2' else base;aa=aggregate(q,amount_base);bb=aggregate(r,amount_base);pair=compare_profiles(q,r,configuration);keys=sorted(x['lipid'] for x in pair['features']) if mode=='response' else sorted(set(aa['keys'] if aa else [])&set(bb['keys'] if bb else []));effects={x['lipid']:(x['query_response'],x['reference_response']) for x in pair['features']}
  def properties(o,v):
   if not v:return {}
   iz={k:i for i,k in enumerate(v['keys'])};z=v.get('z');full=make_view(o,amount_base,'study');fz=full.get('z') if full else None
   ok=[k for k in keys if k in iz];sz=None
   if z is not None and pc.percentage(o) and ok:
    zz=z[:,[iz[k] for k in ok]];sz=zz-np.log2(np.exp2(zz).sum(1))[:,None]
   out={}
   for k in ok:
    i=iz[k];n=o.get('nq',0)
    amt=[float(np.exp2(z[n:,i].mean())),float(np.exp2(z[:n,i].mean()))] if z is not None else [None,None]
    fp=[float(100*np.exp2(fz[n:,full['keys'].index(k)]).mean()),float(100*np.exp2(fz[:n,full['keys'].index(k)]).mean())] if fz is not None and k in full['keys'] else [None,None]
    jj=ok.index(k);sp=[float(100*np.exp2(sz[n:,jj]).mean()),float(100*np.exp2(sz[:n,jj]).mean())] if sz is not None else [None,None]
    se=float(sz[:n,jj].mean()-sz[n:,jj].mean()) if sz is not None else None;fe=float(full['e'][full['keys'].index(k)]) if full and k in full['keys'] else None
    out[k]=dict(amount=amt,full=fp,shared=sp,full_effect=fe,shared_effect=se)
   return out
  ap=properties(q,aa);bp=properties(r,bb);amounts={};composition=[];fullvalues={};features=[];allresponses=[]
  for k in keys:
   empty=dict(amount=[None,None],full=[None,None],shared=[None,None],full_effect=None,shared_effect=None);a=ap.get(k,empty);b=bp.get(k,empty);av=float(aa['e'][aa['keys'].index(k)]) if aa and k in aa['keys'] else effects.get(k,(None,None))[0];bv=float(bb['e'][bb['keys'].index(k)]) if bb and k in bb['keys'] else effects.get(k,(None,None))[1];x,y=effects.get(k,(av,bv));features.append([k,x,y]);amounts[k]=a['amount']+a['full']+b['amount']+b['full'];composition.append([k,a['full_effect'],b['full_effect'],a['shared_effect'],b['shared_effect'],*a['shared'],*b['shared'],*a['full'],*b['full']]);fullvalues[k]=a['full']+b['full'];allresponses.append(dict(lipid=k,query_response=x,reference_response=y,query_amount=a['amount'],reference_amount=b['amount'],query_full=a['full'],reference_full=b['full'],query_shared=a['shared'],reference_shared=b['shared']))
  return clean(dict(features=features,amounts=amounts,composition=composition,fullPercentage=dict(values=fullvalues,pool_features=[len(aa['keys']) if aa else 0,len(bb['keys']) if bb else 0]),original_pool_features=[len(aa['keys']) if aa else 0,len(bb['keys']) if bb else 0],members=[(a.get('chain_view') or {}).get('members',{}) if a else {} for a in [aa,bb]],units=dict(queryUnit=str(q.get('unit','source-defined')),referenceUnit=str(r.get('unit','source-defined'))),rows=allresponses,pair=pair,summary_only=True,sample_level_matrix_exposed=False,amount_definition='Geometric group mean;response is mean-log difference',scope='Individual profile comparison; contributions do not describe an aggregated gene score'))
 @functools.lru_cache(maxsize=128)
 def stored_detail(qid,rid,c):return detail(byid[qid]['profile'],byid[rid]['profile'],c)
 @app.get('/api/legacy/detail')
 def legacy_detail():
  q=request.args.get('query');r=request.args.get('reference');c=request.args.get('configuration','S1|abundance')
  if q not in byid or r not in byid or c not in model.mem:raise ValueError('Choose valid profiles and configuration')
  if q==r:raise ValueError('Choose two distinct profiles; self-comparison exports are unavailable')
  if any(meta[q][k]!=meta[r][k] for k in ['species','direction','quantification']):raise ValueError('Species, perturbation direction or quantification scale differs; no comparable score is available.')
  return jsonify(stored_detail(q,r,c))
 @app.get('/api/legacy/names')
 def original_names():
  pid=request.args.get('id')
  if pid not in byid:raise ValueError('Unknown profile')
  return jsonify(json.loads((ROOT/'original_annotations.json').read_text()).get(pid,{}))
 @functools.lru_cache(maxsize=64)
 def atlas_profile_ranking(qid,c):
  if qid not in byid or c not in model.mem:raise ValueError('Choose a valid query/configuration')
  q=byid[qid];qm=meta[qid];rows=[]
  for r in model.records:
   if r['id']==qid:continue
   mm=meta[r['id']]
   if qm['species']!=mm['species'] or qm['direction']!=mm['direction'] or qm['quantification']!=mm['quantification']:d=dict(score=None,shared=0,status='incompatible_context')
   else:d=compare_profiles(q['profile'],r['profile'],c)
   rows.append(dict(reference_id=r['id'],profile=mm['profile_display'],reference_source_family=mm['source_family'],reference_species=mm['species'],reference_direction=mm['direction'],score=d['score'],shared_features=d['shared'],minimum_features=pc.MIN[c.split('|')[0]],status=d['status'],reference_QC=model.qc.loc[(r['id'],c),'QC_status'],primary_reference_eligible=r['id'] in model.mem[c]))
  ordered=sorted(rows,key=lambda row:-(row['score'] if row['score'] is not None else float('-inf')))
  rank=0
  for row in ordered:
   if row['score'] is not None:rank+=1;row['rank']=rank
   else:row['rank']=None
  return clean(dict(rows=ordered,scope='Exploratory Atlas480 profile comparison; same-study comparisons are included. This is not an aggregated gene ranking.'))
 # Expose already available catalog rankings without scheduling calculations.
 # Only public Atlas IDs enter this bounded cache; upload/private jobs never do.
 from atlas_ranking_cache import reader
 persistent_rankings=reader(model)
 saved_rankings=collections.OrderedDict()
 def saved_ranking(qid,c):
  if qid not in byid or c not in model.mem:raise ValueError('Choose a valid query/configuration')
  key=(qid,c)
  if key in saved_rankings:saved_rankings.move_to_end(key);return saved_rankings[key]
  return persistent_rankings(qid).get(c)
 def cached_ranking(qid,c):
  key=(qid,c)
  if key in saved_rankings:saved_rankings.move_to_end(key);return saved_rankings[key]
  persisted=persistent_rankings(qid)
  result=persisted[c] if c in persisted else atlas_profile_ranking(qid,c);saved_rankings[key]=result
  while len(saved_rankings)>64:saved_rankings.popitem(last=False)
  return result
 app.extensions['lcm_atlas_profile_ranking']=cached_ranking
 @app.get('/api/legacy/cached-rankings')
 def cached_rankings():
  qid=request.args.get('query')
  if qid not in byid:raise ValueError('Choose a valid Atlas profile')
  persisted=persistent_rankings(qid)
  response=jsonify(version=model.version,query_profile_id=qid,configurations=getattr(persisted,'configurations',None),results={**persisted,**{c:data for (pid,c),data in saved_rankings.items() if pid==qid}})
  if 'gzip' in request.accept_encodings:
   import gzip
   response.set_data(gzip.compress(response.get_data(),compresslevel=1));response.headers['Content-Encoding']='gzip';response.headers['Vary']='Accept-Encoding'
  return response
 @app.get('/api/legacy/ranking')
 def legacy_ranking():
  qid=request.args.get('query');c=request.args.get('configuration','S1|abundance');saved=saved_ranking(qid,c)
  if saved is not None:return jsonify(saved)
  # A genuine missing result retains the shared heavy-analysis rate limit.
  limited=app.extensions['lcm_charge_analysis']()
  if limited is not None:return limited
  return jsonify(cached_ranking(qid,c))
 @app.post('/api/legacy/analyze')
 def legacy_analyze():
  body=request.get_json();o=opts(body.get('options',{}));z=model.analyze(body.get('csv',''),o);lookup={x['reference_id']:x for x in z['pairs']};rows=[]
  for r in model.records:
   p=lookup.get(r['id'],{});rows.append(dict(reference_id=r['id'],profile=meta[r['id']]['gene']+' · '+meta[r['id']]['context'],self=False,score=p.get('score'),shared_features=p.get('shared',0),status=p.get('status','reference_QC_or_context'),minimum_features=z['minimum_features'],rows=[],quantities={},compositionRows={},units={},poolCounts=[0,0]))
  rows.sort(key=lambda x:x['score'] if x['score'] is not None else -2,reverse=True)
  return jsonify(clean(dict(api_version=1,processing='server',atlas_sha256=model.version['atlas_sha256'],reference_profiles=z['reference_profiles'],results=rows,matched=z['recognized_lipids'],total=len(z['mapping']),repeats=0,unmatched=[r.get('original','') for r in z['mapping'] if r['status']!='retained'],mode=o['configuration'].split('|')[1],warnings=z['warnings'],query_QC=z['QC'],gene_rankings=z['rankings'])))
 @app.post('/api/legacy/upload-pair')
 def legacy_upload_pair():
  d=request.get_json();o=opts(d.get('options',{}));rid=d.get('reference_id');q,_,_=model.parse(d.get('csv',''),o)
  if rid not in byid:raise ValueError('Unknown reference')
  if rid not in model.membership(o['configuration'],o.get('reference_mode','formal')) or meta[rid]['species']!=str(o.get('species','10090')) or meta[rid]['direction']!=o.get('direction','LOF'):raise ValueError('Reference excluded by selected membership or biological context')
  return jsonify(detail(q,byid[rid]['profile'],o['configuration']))
 # PublicdescriptiveCERS2controller gets onepair's aggregatevalues only, never source samples.
 @app.get('/api/legacy/cers2')
 def cers2():
  rs=[r for r in model.records if r['source']=='cers2_18tissues_2025'];c=request.args.get('configuration','S1|abundance');query=next((r for r in rs if 'bone' in str(r['profile'].get('context','')).lower()),rs[0]);rid=request.args.get('reference');ref=byid[rid] if rid in {r['id'] for r in rs} else next((r for r in rs if 'thymus' in str(r['profile'].get('context','')).lower()),rs[-1]);rows=[]
  cls=request.args.get('class','')
  if c not in model.mem:raise ValueError('Unknown configuration')
  if cls and not c.startswith('individual-'):raise ValueError('Class-specific scoring applies to the original chain view only')
  def selected(o):
   if not cls:return o
   z=dict(o)
   for k in ['parents','mols','mol_meta']:
    if isinstance(o.get(k),dict):z[k]={a:v for a,v in o[k].items() if (v.get('cls') if k=='mol_meta' else pc.properties(str(a).replace('|',' ',1))['class'])==cls}
   return z
  qp=selected(query['profile']);rp=selected(ref['profile'])
  for r in rs:
   z=compare_profiles(qp,selected(r['profile']),c);rows.append(dict(id=r['id'],name=str(r['profile'].get('context') or r['id']),score=z['score'],shared=z['shared'],self=r['id']==query['id']))
  return jsonify(clean(dict(query=query['id'],reference=ref['id'],ranking=rows,detail=detail(qp,rp,c),scoring_class=cls,available_classes=sorted(set(meta[query['id']]['lipid_classes'])|set(meta[ref['id']]['lipid_classes'])),QC=[meta[query['id']]['QC_status'],meta[ref['id']]['QC_status']],scope='Same-study CERS2 example; not part of the External39 validation cohort')))

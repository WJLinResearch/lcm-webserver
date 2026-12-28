"""Query-fixed hierarchical weighted RRF, k=10. No outcome-dependent selection."""
from collections import defaultdict
from pathlib import Path
import json,uuid
import numpy as np
import pandas as pd
from scipy.stats import rankdata

K=10
FAMILIES=('Species','Molecular','Class','Chain')
def family(cid):
 b=cid.split('|')[0]
 return {'S1':'Species','S2':'Molecular','C1':'Class','C2':'Class'}.get(b,'Chain')
def hierarchy(cid):
 b,m=cid.split('|');rep={'abundance':'Amount','study':'Percentage','matched':'Percentage','response':'Response'}[m];tail=[rep]+([m] if rep=='Percentage' else [])
 return [family(cid)]+(b.split('-') if family(cid)=='Chain' else [])+tail

def hierarchical_weights(configurations,family_weights=None):
 cids=sorted(set(configurations));tree={}
 for cid in cids:
  node=tree
  for part in hierarchy(cid):node=node.setdefault(part,{})
  if '_leaf' in node:raise ValueError('Duplicate canonical configuration branch')
  node['_leaf']=cid
 weights={};custom={f:1. for f in FAMILIES} if family_weights is None else {f:float(family_weights.get(f,0)) for f in FAMILIES}
 if any(not np.isfinite(v) or v<0 for v in custom.values()):raise ValueError('Family weights must be finite and nonnegative')
 den=sum(custom[k] for k in tree)
 if not tree:return {}
 if den<=0:raise ValueError('Eligible family weights must sum to a positive value')
 def descend(node,w):
  if '_leaf' in node:weights[node['_leaf']]=w;return
  for child in sorted(node):descend(node[child],w/len(node))
 for f in sorted(tree):descend(tree[f],custom[f]/den)
 assert np.isclose(sum(weights.values()),1)
 return weights

def fuse(rankings,weights,availability=None,missing=None):
 targets=sorted({g for cid in weights for g in rankings.get(cid,{})});rows=[]
 for target in targets:
  ranks={cid:rankings.get(cid,{}).get(target) for cid in sorted(weights)};contributions={f:0. for f in FAMILIES};available=[];why={}
  for cid,w in weights.items():
   rank=ranks[cid]
   if rank is not None:contributions[family(cid)]+=w/(K+rank);available.append(cid)
   elif availability is not None and target not in availability.get(cid,set()):why[cid]='not_in_reference'
   else:why[cid]=(missing or {}).get((cid,target),'insufficient_shared_features_or_nonfinite_pair')
  rows.append(dict(target=target,score=float(sum(contributions.values())),configuration_ranks=ranks,family_contributions=contributions,available_configurations=sorted(available),applicable_total_weight=float(sum(weights[c] for c in available)),missing_evidence=why))
 rows.sort(key=lambda r:(-r['score'],r['target']))
 for rank,row in enumerate(rows,1):row['rank']=rank
 return rows

def aggregate_pairs(pairs,allowed=None):
 valid=[r for r in pairs if r['score'] is not None and (allowed is None or r['reference_id'] in allowed)]
 if not valid:return [],[]
 df=pd.DataFrame(valid);ss=df.groupby(['target','source_family']).agg(score=('score','mean'),profiles=('reference_id','size'),shared=('shared','mean')).reset_index();gg=ss.groupby('target').agg(score=('score','mean'),source_families=('source_family','size')).reset_index();gg['rank']=rankdata(-gg.score,method='average')
 return gg.sort_values(['rank','target']).to_dict('records'),ss.to_dict('records')

def coverage_warning(q):
 from .runtime.observed_sum import member_coverage
 result=dict(group_membership_unequal=False,interpretation='Observed eligible signals; not complete biological totals or composition')
 if not isinstance(q.get('nq'),int):return result
 values=list((q.get('log_values') or q.get('parents') or {}).values())
 if values:
  audit=member_coverage(values,q);result.update(audit)
 return result

def established(cid):
 path=Path(__file__).with_name('qc_specification.json')
 if path.exists():return bool(json.load(open(path))['configurations'].get(cid,{}).get('established'))
 return cid.split('|')[0] in ['S1','S2','C1'] and not cid.endswith('|matched')

def analyze_multi(model,text,opts):
 from .core import pc,make_view,compare_views,qc_component
 if opts.get('reference_mode','formal')!='formal':raise ValueError('Main Integrated/Automatic requires Standard references')
 tax=str(opts.get('species','10090'));direction=opts.get('direction','LOF')
 if direction not in ['LOF','GOF']:raise ValueError('Functional direction must be LOF or GOF')
 q,mapping,verified=model.parse(text,opts);requested=opts.get('configurations',pc.CIDS) if opts.get('analysis_mode')=='integrated' else pc.CIDS
 if not isinstance(requested,list):raise ValueError('configurations must be a list')
 if any(c not in pc.CIDS for c in requested):raise ValueError('Unknown requested configuration')
 if opts.get('families'):requested=[c for c in requested if family(c) in opts['families']]
 results={};diagnostics=[];availability={};rankmaps={};refs_cache=getattr(model,'_extension_views',{});model._extension_views=refs_cache
 for cid in sorted(set(requested)):
  b,m=cid.split('|');reason='';v=None;ids=set();available=set();pairs=[]
  if m=='matched':reason='Shared-panel excluded from main quality-aware integration'
  elif not established(cid):reason='Configuration biological QC method not established'
  else:
   v=make_view(q,b,m)
   if not v or len(v['keys'])<pc.MIN[b]:reason='Insufficient measurement/structure/features'
   elif not np.isfinite(v['e']).all() or np.linalg.norm(v['e'])<=1e-14:reason='Nonfinite or zero-norm query'
   else:
    ids=model.membership(cid,'formal')
    relevant=[r for r in model.records if r['id'] in ids and (r['metadata'].get('canonical_target') or r['target']).split('|')[0]==tax and r['metadata'].get('functional_direction')==direction and r['source']!=q['source']]
    available={r['metadata'].get('canonical_target') or r['target'] for r in relevant}
    if not relevant:reason='No Standard references after species/direction/source exclusion'
    else:
     pair_eligible=False
     for r in relevant:
      key=(r['id'],cid)
      if key not in refs_cache:refs_cache[key]=make_view(r['profile'],b,m)
      rv=refs_cache[key]
      if rv and len(set(v['keys'])&set(rv['keys']))>=pc.MIN[b]:pair_eligible=True
     if not pair_eligible:reason='No technically eligible shared-feature pair'
  diagnostics.append(dict(configuration=cid,eligible=not bool(reason),reason=reason,query_features=len(v['keys']) if v else 0,reference_targets=len(available)))
  if reason:continue
  for r in relevant:
   d=compare_views(q,v,r['profile'],refs_cache[(r['id'],cid)],cid);pairs.append(dict(reference_id=r['id'],target=r['metadata'].get('canonical_target') or r['target'],source_family=r['source'],score=d['score'],shared=d['shared'],status=d['status']))
  ranked,ss=aggregate_pairs(pairs);availability[cid]=available;rankmaps[cid]={r['target']:r['rank'] for r in ranked}
  queryqc=qc_component(q,b,m,verified,int(opts.get('qc_seed',0)),True)
  if opts.get('known_failed_qc'):queryqc.update(status='failed',reason='User-declared prior failed QC; exploratory query interpretation')
  results[cid]=dict(rankings=ranked,source_scores=ss,pairs=pairs,QC=queryqc,response_diagnostics=v.get('diagnostics',{}))
 weights=hierarchical_weights(list(results),opts.get('family_weights'));ranked=fuse(rankmaps,weights,availability);coverage=coverage_warning(q)
 warnings=['Integrated score is weighted RRF, not a probability or independent evidence. Reference availability and candidate-list size can favor well-covered targets.']
 if coverage['group_membership_unequal']:warnings.append('Observed feature membership differs between groups; amount and percentage changes can reflect missingness.')
 return pc.clean(dict(analysis_id=str(uuid.uuid4()),analysis_mode=opts.get('analysis_mode'),algorithm='hierarchical_weighted_RRF_k10',configuration='Integrated',version=model.version,reference_mode='formal',rankings=ranked,weights=weights,configuration_eligibility=diagnostics,configuration_results=results,coverage_diagnostics=coverage,scoreable_candidate_genes=len(ranked),mapping=mapping.to_dict('records'),warnings=warnings,QC=dict(status='configuration_specific',reason='Inspect each configuration independently; no transferred global pass'),gene_contributions=[],pair_contributions=[],source_scores=[],pairs=[],recognized_lipids=int(mapping.status.eq('retained').sum()),reference_profiles=len({p['reference_id'] for r in results.values() for p in r['pairs']}),privacy='Input/result in request memory or existing private temporary job; no new retention mechanism'))


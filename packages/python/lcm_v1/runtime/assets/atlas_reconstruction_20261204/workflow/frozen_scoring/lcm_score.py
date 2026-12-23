#!/usr/bin/env python3
"""Frozen Species, matched-panel and RRF inference from numerical lipid inputs."""
from pathlib import Path
import sys,json,argparse,hashlib
R=Path(__file__).resolve().parent
sys.path.insert(0,str(R/'vendor/comprehensive_benchmark_20261203/scripts'))
from cb_common import FullAdapter,full_native,FIDS,VIEWS,safe_cos,rankfusion
from cb_engine import Engine,ranksim,rrf
import numpy as np,pandas as pd
from scipy.stats import rankdata
from profile_io import load
sys.path.insert(0,str(R/'vendor/connectivity_map_20261201/scripts'))
from engine import parse_input

class FrozenSearch:
 def __init__(self,records):
  self.records=records;self.objects=[r['profile'] for r in records];self.targets=np.array([r['target'] for r in records]);self.sources=np.array([r['source'] for r in records])
 def score(self,query,exclude_sources=(),policy='Extended'):
  ids=[j for j,r in enumerate(self.records) if r['genetic_reference'] and r['admission'].get(policy,False) and r['source'] not in exclude_sources]
  if not ids:raise ValueError('No references eligible under this source exclusion and policy')
  refs=[self.objects[i] for i in ids];ad=FullAdapter([query]+refs);qv=ad.natives[0].get('S1');raw=np.full((len(ids),2),np.nan);mat=np.full((len(ids),10),np.nan);profiles=[];fp=[];features=[]
  for k,j in enumerate(ids):
   r=self.records[j];rv=ad.natives[k+1].get('S1');keys=sorted(set(qv['keys'])&set(rv['keys'])) if qv and rv else [];qp={a:i for i,a in enumerate(qv['keys'])} if qv else {};rp={a:i for i,a in enumerate(rv['keys'])} if rv else {};x=np.array([qv['e'][qp[a]] for a in keys]);y=np.array([rv['e'][rp[a]] for a in keys]);allowed=r['fingerprints'].get(policy,[])
   if len(keys)>=15 and 'S1' in allowed:raw[k]=[safe_cos(x,y),ranksim(x,y)]
   _,mat[k],info=ad.score(0,k+1)
   for h,fid in enumerate(VIEWS):
    if fid not in allowed:mat[k,h]=np.nan
    fp.append(dict(reference_id=r['id'],reference_target=r['target'],source=r['source'],fingerprint=fid,score=mat[k,h],eligible=fid in allowed,shared_parents=info['shared_parents'],shared_molecular=info['shared_molecular'],query_scale=info['query_scale'],reference_scale=info['reference_scale']))
   profiles.append(dict(reference_id=r['id'],reference_target=r['target'],source=r['source'],Species=raw[k,0],Spearman=raw[k,1],shared_lipids=len(keys),query_coverage=len(keys)/len(qv['keys']) if qv else 0,reference_coverage=len(keys)/len(rv['keys']) if rv else 0))
   features.extend(dict(reference_id=r['id'],lipid=a,query_log2FC=float(b),reference_log2FC=float(c),product=float(b*c),same_direction=bool(b*c>0)) for a,b,c in zip(keys,x,y))
  # Call the frozen source-balanced aggregation method verbatim.
  targets,graw=Engine.aggregate(self,ids,raw);_,gmat=Engine.aggregate(self,ids,mat)
  scores=dict(Species=graw[:,0],Spearman=graw[:,1],Matched=rankfusion(gmat,[[0],[1,2,3],[4,5,6,7,8,9]]));scores['FixedRRF']=rrf([scores[m] for m in ['Species','Spearman','Matched']])
  rows=[]
  for method in ['Species','Matched','FixedRRF']:
   z=scores[method];good=np.isfinite(z);rank=np.full(len(z),np.nan);rank[good]=rankdata(-z[good],method='average')
   inverse=np.full(len(z),np.nan)
   if method=='Species':
    neg=good&(z<0)
    if neg.any():inverse[neg]=rankdata(z[neg],method='average')
   for t,v,rk,iv in zip(targets,z,rank,inverse):rows.append(dict(query_id=query['id'],reference_target=t,method=method,score=v,rank=rk,inverse_rank=iv,scorable=bool(np.isfinite(v)),positive_evidence=bool(v>0) if method=='Species' and np.isfinite(v) else False,inverse_evidence=bool(v<0) if method=='Species' and np.isfinite(v) else False))
  qfeatures=[dict(fingerprint=f,feature=k,response=float(v)) for f,a in ad.natives[0].items() for k,v in zip(a['keys'],a['e'])]
  return dict(rankings=pd.DataFrame(rows),profiles=pd.DataFrame(profiles),fingerprints=pd.DataFrame(fp),paired_features=pd.DataFrame(features),query_fingerprints=pd.DataFrame(qfeatures),audit=dict(reference_profiles=len(ids),candidate_genes=len(targets),excluded_sources=list(exclude_sources),policy=policy,query_id=query['id'],mode='unchanged frozen numerical inference',methods=['Species','Matched','FixedRRF'],minimum_S1=15,query_truth_used_for_inference=False,no_model_fitting=True))

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--library',required=True);group=p.add_mutually_exclusive_group(required=True);group.add_argument('--input');group.add_argument('--query-profile');group.add_argument('--prepared-queries');p.add_argument('--query-id');p.add_argument('--mode',choices=['log2FC','quantities','samples'],default='log2FC');p.add_argument('--controls');p.add_argument('--treatments');p.add_argument('--quantification',default='relative_intensity_proxy');p.add_argument('--source',default='uploaded');p.add_argument('--exclude-sources',default='');p.add_argument('--policy',choices=['Full','Extended','Core'],default='Extended');p.add_argument('--output',required=True);a=p.parse_args();library=load(a.library);records=library['records'];exclude=[s for s in a.exclude_sources.split(',') if s]
 if a.query_profile:
  query=next(r['profile'] for r in records if r['id']==a.query_profile)
  # The source exclusion is automatic for every existing-profile demonstration.
  if query['source'] not in exclude:exclude.append(query['source'])
 elif a.prepared_queries:
  if not a.query_id:raise ValueError('--prepared-queries requires an explicit --query-id')
  query=next(o for o in load(a.prepared_queries) if o['id']==a.query_id)
  if query['source'] not in exclude:exclude.append(query['source'])
 else:
  df=pd.read_csv(a.input)
  # Keep the existing MVP duplicate-measurement protection for quantitative inputs.
  if a.mode!='log2FC':
   from profiles import annotate
   lc=next((c for c in df if c.lower() in ['lipid','lipid_name']),None);groups={}
   if lc:
    for name in df[lc]:
     x=annotate(str(name))
     if x:groups.setdefault(x['key'],[]).append(x.get('mol',''))
   if any(len(v)>1 and (any(x in ['',None] for x in v) or len(set(v))<len(v)) for v in groups.values()):raise ValueError('Duplicate or overlapping parent/molecular quantitative entities;use a verified source preparer or resolve independent measurements first')
  query=parse_input(df,a.mode,a.controls.split(',') if a.controls else None,a.treatments.split(',') if a.treatments else None,a.quantification);query['source']=a.source
  if a.source!='uploaded' and a.source not in exclude:exclude.append(a.source)
 result=FrozenSearch(records).score(query,exclude,a.policy);out=Path(a.output);out.mkdir(parents=True,exist_ok=True)
 for name,df in result.items():
  if isinstance(df,pd.DataFrame):df.to_csv(out/(name+'.csv'),index=False)
 audit=result['audit'];input_path=a.input or a.prepared_queries;audit.update(library_sha256=hashlib.sha256(Path(a.library).read_bytes()).hexdigest(),library_scope=library.get('scope'),input_sha256=hashlib.sha256(Path(input_path).read_bytes()).hexdigest() if input_path else None);(out/'audit.json').write_text(json.dumps(audit,indent=2));print(json.dumps(audit,indent=2))
if __name__=='__main__':main()

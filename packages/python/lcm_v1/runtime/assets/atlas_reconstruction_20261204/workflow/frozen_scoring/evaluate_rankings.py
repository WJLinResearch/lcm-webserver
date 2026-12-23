#!/usr/bin/env python3
"""Standalone frozen-case evaluator. Python standard library only; no lipid scoring."""
import argparse,csv,gzip,json,math
from pathlib import Path
from collections import defaultdict

def rows(path):
 opener=gzip.open if str(path).endswith('.gz') else open
 with opener(path,'rt',newline='',encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def finite(s):
 try:v=float(s);return v if math.isfinite(v) else None
 except (ValueError,TypeError):return None

def evaluate(cases,universe,predictions):
 truth={r['query_id']:r for r in cases}
 if len(truth)!=len(cases):raise ValueError('Duplicate query in case manifest')
 eligible=defaultdict(set)
 for r in universe:
  q,t=r['query_id'],r['reference_target']
  if q not in truth:raise ValueError('Unknown universe query')
  if t in eligible[q]:raise ValueError('Duplicate candidate in universe')
  eligible[q].add(t)
 scores=defaultdict(dict)
 for r in predictions:
  q,t=r['query_id'],r['reference_target']
  if q not in truth or t not in eligible[q]:raise ValueError('Unknown query or candidate')
  if t in scores[q]:raise ValueError('Duplicate query-candidate prediction')
  value=finite(r.get('score'))
  if value is None and str(r.get('score','')).strip().lower() not in ['', 'nan','na','none','null']:raise ValueError('Invalid or infinite score')
  scores[q][t]=value
 if set(scores)!=set(truth):raise ValueError('All frozen queries must be supplied')
 result=[]
 for q,c in truth.items():
  if set(scores[q])!=eligible[q]:raise ValueError('Every eligible candidate must be supplied, with explicit NA when unscorable')
  vals={t:s for t,s in scores[q].items() if s is not None};target=c['target'];v=vals.get(target);n=len(vals);r=dict(query_id=q,target=target,source=c['source'],target_present=target in eligible[q],scorable_positive=v is not None,scorable_candidates=n,correct_score=v,rank=None,tie_size=0,MRR=0.,random_Top10=min(10/n,1) if n and v is not None else 0.)
  if v is not None:
   above=sum(x>v for x in vals.values());ties=sum(x==v for x in vals.values());lo=above+1;r.update(rank=lo+(ties-1)/2,tie_size=ties,MRR=sum(1/i for i in range(lo,lo+ties))/ties)
  for k in [1,3,5,10,20]:r['Top'+str(k)]=min(max((k-above)/ties,0),1) if v is not None else 0.
  result.append(r)
 def avg(v):return sum(v)/len(v) if v else None
 def macro(key,metric):
  g=defaultdict(list)
  for r in result:g[r[key]].append(float(r[metric]))
  return avg([avg(v) for v in g.values()])
 scored=[r for r in result if r['scorable_positive']]
 summary=dict(queries=len(result),targets=len({r['target'] for r in result}),sources=len({r['source'] for r in result}),positive_scorable=len(scored),coverage=len(scored)/len(result),Top10_hits=sum(r['Top10'] for r in result),MRR=avg([r['MRR'] for r in result]),target_macro_Top10=macro('target','Top10'),source_macro_Top10=macro('source','Top10'),conditional_Top10=avg([r['Top10'] for r in scored]),target_macro_random=macro('target','random_Top10'))
 for k in [1,3,5,10,20]:summary['Top'+str(k)]=avg([r['Top'+str(k)] for r in result])
 return summary,result

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--cases',required=True);p.add_argument('--universe',required=True);p.add_argument('--predictions',required=True);p.add_argument('--output',required=True);a=p.parse_args();summary,out=evaluate(rows(a.cases),rows(a.universe),rows(a.predictions));d=Path(a.output);d.mkdir(parents=True,exist_ok=True);(d/'metrics.json').write_text(json.dumps(summary,indent=2))
 with (d/'per_query_metrics.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=out[0]);w.writeheader();w.writerows(out)
 print(json.dumps(summary,indent=2))
if __name__=='__main__':main()

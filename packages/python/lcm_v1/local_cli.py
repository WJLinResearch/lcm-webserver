"""Local user-data bridge for R; delegates to the existing frozen functions."""
import argparse,json
from pathlib import Path
from . import prepare_input,__version__
from .core import pc,make_view,compare_profiles,request_scoped

@request_scoped
def execute(payload):
 config=payload.get('configuration','S1|abundance')
 if config not in pc.CIDS:raise ValueError('Unknown fingerprint configuration')
 query,_,_=prepare_input(payload['query'],payload.get('options') or {})
 if payload['operation']=='fingerprint':
  base,mode=config.split('|')
  if mode=='matched':raise ValueError('Shared-panel Percentage is pair-specific; use local pair comparison')
  view=make_view(query,base,mode)
  if view is None:raise ValueError('Input does not support this fingerprint')
  result=dict(configuration=config,features=[dict(feature=k,response=float(v)) for k,v in zip(view['keys'],view['e'])],minimum_shared_features=pc.MIN[base])
 elif payload['operation']=='compare':
  reference,_,_=prepare_input(payload['reference'],payload.get('reference_options') or payload.get('options') or {})
  result=dict(configuration=config,**compare_profiles(query,reference,config))
 else:raise ValueError('Choose fingerprint or compare')
 return pc.clean(dict(**result,version=__version__,scope='user_supplied_local_profiles',QC_executed=False,Atlas_accessed=False))

def main():
 p=argparse.ArgumentParser(description='Local fingerprints or pair comparisons; no Atlas, network or QC rerun')
 p.add_argument('--input',required=True);p.add_argument('--output',required=True);a=p.parse_args()
 result=execute(json.loads(Path(a.input).read_text()))
 Path(a.output).write_text(json.dumps(result,ensure_ascii=False,allow_nan=False,indent=2)+'\n')
if __name__=='__main__':main()

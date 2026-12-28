"""Explicit local or protected-Atlas workflow; importing this file sends no data."""
import argparse,json
from pathlib import Path
from lcm_v1 import prepare_input,LCMClient
from lcm_v1.core import make_view,compare_profiles,pc

def main():
 p=argparse.ArgumentParser();p.add_argument('mode',choices=['local','atlas']);p.add_argument('input');p.add_argument('--reference');p.add_argument('--base');p.add_argument('--species');p.add_argument('--direction',choices=['LOF','GOF']);p.add_argument('--configuration',default='S1|abundance');p.add_argument('--options',help='JSON containing existing engine options');p.add_argument('--output',required=True);a=p.parse_args()
 options=json.loads(Path(a.options).read_text()) if a.options else {'input_mode':'log2FC'};text=Path(a.input).read_text()
 if a.mode=='local':
  if not a.reference:p.error('local mode requires --reference to your own comparable profile')
  q,mapping,_=prepare_input(text,options);r,_,_=prepare_input(Path(a.reference).read_text(),options);base,mode=a.configuration.split('|');view=None if mode=='matched' else make_view(q,base,mode)
  out=dict(scope='user_supplied_local_profiles',QC_executed=False,Atlas_accessed=False,mapping=mapping.to_dict('records'),fingerprint=None if view is None else [dict(feature=k,response=float(v)) for k,v in zip(view['keys'],view['e'])],comparison=compare_profiles(q,r,a.configuration))
 else:
  if not a.base or not a.species or not a.direction:p.error('atlas mode requires --base, --species and --direction; input is then sent to that service')
  options.update(species=a.species,direction=a.direction,configuration=a.configuration);out=LCMClient(a.base).analyze(text,options)
 Path(a.output).write_text(json.dumps(pc.clean(out),ensure_ascii=False,allow_nan=False,indent=2)+'\n')
if __name__=='__main__':main()

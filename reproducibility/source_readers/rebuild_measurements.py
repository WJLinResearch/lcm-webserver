"""Rebuild prepared profiles from portable source rows in an isolated environment.

No accepted catalog is read. No QC, new benchmark, threshold or weight tuning.
"""
from pathlib import Path
import argparse, hashlib, json, time
import numpy as np
import pandas as pd
from lcm_v1.core import pc,make_view
from lcm_v1.runtime.input_policy import parse_uploaded

ap=argparse.ArgumentParser();ap.add_argument('--inputs',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);ap.add_argument('--limit',type=int);args=ap.parse_args()
args.output.mkdir(parents=True,exist_ok=True)
manifest=pc.pio.load(args.inputs/'MANIFEST.json.gz');checks=[];start=time.time()
for i,m in enumerate(manifest['profiles'][:args.limit]):
 if (args.output/m['filename']).exists():
  saved=pc.pio.load(args.output/m['filename'])
  if pc.hash_profile(saved['profile'])==m['expected_profile_sha256']:
   checks.append({'profile_id':m['profile_id'],'source_family':m['source_family'],'status':'PASS','expected_sha256':m['expected_profile_sha256'],'actual_sha256':m['expected_profile_sha256'],'rows':m['rows'],'reused_verified_rebuild':True});continue
 p=args.inputs/m['filename'];assert hashlib.sha256(p.read_bytes()).hexdigest()==m['sha256'];a=pc.pio.load(p);raw=a['rows'];opts=a['options'];names=[r['original_name'] for r in raw]
 if opts['mode']=='log2FC':frame=pd.DataFrame({'lipid':names,'log2FC':[r.get('response',np.nan) for r in raw]})
 else:frame=pd.DataFrame(np.asarray([r['source_values'] for r in raw]),columns=opts['treatments']+opts['controls']).assign(lipid=names)
 q,mapping=parse_uploaded(frame,opts,canonical_annotations=a['annotations'])
 for k,v in a['restore_fields'].items():q[k]=v
 if a['kind']=='source_sample_derived_summary':
  sv=make_view(q,'S1');mv=make_view(q,'S2');q=dict(q,parents={},mols={},mol_meta={},summary=dict(zip(sv['keys'],map(float,sv['e']))) if sv else {},summary_molecular=dict(zip(mv['keys'],map(float,mv['e']))) if mv else {},summary_only=True)
 # The distributable client adds a redundant annotation transport cache for
 # summary uploads. The frozen accepted preparation omitted that field.
 # Remove this cache to reproduce the original interchange object exactly;
 # source rows, annotations, effects and all numerical arrays are unchanged.
 q.pop('canonical_annotations',None);q.pop('summary_annotations',None);q['_annotation_table_sha256']=a['annotation_table_sha256'];q['_acceptance_status']='PREPARATION_ONLY_NOT_ACCEPTED_CATALOG'
 actual=pc.hash_profile(q);passed=actual==a['expected_profile_sha256'];checks.append({'profile_id':a['profile_id'],'source_family':a['source_id'],'status':'PASS' if passed else 'FAIL','expected_sha256':a['expected_profile_sha256'],'actual_sha256':actual,'rows':len(raw)})
 if passed:pc.pio.save(args.output/m['filename'],{'profile_id':a['profile_id'],'profile':q})
 else:pc.pio.save(args.output/('failed-'+m['filename']),{'profile_id':a['profile_id'],'profile':q})
 pc.ns['NATIVE_CACHE'].clear()
 if i%40==0:print(json.dumps({'profiles_completed':i+1,'passed':sum(c['status']=='PASS' for c in checks),'seconds':round(time.time()-start,1)}),flush=True)
report={'status':'PASS' if all(x['status']=='PASS' for x in checks) else 'FAIL','profiles':len(checks),'source_families':len({x['source_family'] for x in checks}),'rows':sum(x['rows'] for x in checks),'passed':sum(x['status']=='PASS' for x in checks),'seconds':time.time()-start,'checks':checks,'accepted_catalog_read':False,'QC_recalculated':False,'benchmark_recalculated':False,'scope':'Exact prepared-profile hashes from portable processed source rows plus frozen annotations; not original accession reacquisition; full catalog metadata/QC recomputation not claimed'}
(args.output/'RECONSTRUCTION_VERIFIED.json').write_text(json.dumps(report,indent=2));print(json.dumps({k:v for k,v in report.items() if k!='checks'}),flush=True)
if report['status']!='PASS':raise SystemExit(1)

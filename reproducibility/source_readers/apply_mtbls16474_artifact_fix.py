"""Targeted input correction; immutable originals and scientific functions unchanged.
Requires explicit recipe/source/output paths. Keeps source aliases in a sidecar.
"""
from pathlib import Path
import argparse,json,gzip,hashlib,re
p=argparse.ArgumentParser();p.add_argument('--recipe',type=Path,required=True);p.add_argument('--sources',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();x=json.load(gzip.open(a.recipe,'rt'));assert x['profile_id']=='LCM_FINAL_MERGED__c0dcae4347294638f118';fs=x['original_files'];assert len(fs)==2;expected='31d121dfd23f586ca74485238f8cccd1c6011db379077e5cebeb900472bcedc0'
for f in fs:assert f['sha256']==expected and hashlib.sha256((a.sources/f['file_id']/f['filename']).read_bytes()).hexdigest()==expected
# Deterministic filename representative; no assertion about the true ion mode.
keep=min(fs,key=lambda f:f['filename']);aid=re.sub(r'^[a-f0-9]{8,24}__','',keep['filename']);ix=[i for i,r in enumerate(x['rows']) if r['analysis_id']==aid];assert len(ix)==1785
other=[i for i in range(len(x['rows'])) if i not in set(ix)];assert len(other)==len(ix)
for i,j in zip(ix,other):assert (x['rows'][i]['original_name'],x['rows'][i]['original_row'])==(x['rows'][j]['original_name'],x['rows'][j]['original_row'])
x['rows']=[x['rows'][i] for i in ix];x['annotations']=[x['annotations'][i] for i in ix];x['options']['_source_exclusions']=[x['options']['_source_exclusions'][i] for i in ix];x['options']['_trusted_source_row_limit']=1785;x['original_files']=[keep];x['annotation_table_sha256']=hashlib.sha256(json.dumps(x['annotations'],sort_keys=True,separators=(',',':')).encode()).hexdigest();x['expected_profile_sha256']='b9152e9252ed30ab7c359b68bf51f5e6500c493289b322511b386262423551d7';a.output.parent.mkdir(parents=True,exist_ok=True)
with gzip.open(a.output,'wt') as f:json.dump(x,f)
(a.output.parent/'ARTIFACT_ALIASES.json').write_text(json.dumps(dict(profile_id=x['profile_id'],all_source_aliases=fs,representative=keep,deduplicated_rows=1785,ion_mode='UNRESOLVED_REPOSITORY_LABEL_CONFLICT',source_bytes_modified=False,within_file_duplicate_policy_unchanged=True),indent=2));print('PASS targeted corrected recipe; original retained unchanged')

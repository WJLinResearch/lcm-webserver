import argparse,json
from pathlib import Path
from . import LCM,prepare_input,__version__
from .core import pc
from .runtime.canonical_annotations import PARSER_VERSION,TAXONOMY_VERSION,CONTRACT_VERSION

p=argparse.ArgumentParser(description='LCM research candidate; controlled catalog required for analysis')
p.add_argument('--atlas');p.add_argument('--input',required=True);p.add_argument('--options');p.add_argument('--output',required=True)
p.add_argument('--prepare-only',action='store_true',help='Prepare input without catalog/QC/reference ranking')
a=p.parse_args();text=Path(a.input).read_text();options=json.loads(Path(a.options).read_text()) if a.options else {}
if a.prepare_only:
 q,mapping,verified=prepare_input(text,options)
 result=dict(prepared_input=pc.pio.encode(q),mapping=pc.clean(mapping.to_dict('records')),biological_design_verified=verified,
             version=__version__,parser_version=PARSER_VERSION,taxonomy_version=TAXONOMY_VERSION,annotation_contract=CONTRACT_VERSION,
             QC_executed=False,ranking_executed=False)
else:
 if not a.atlas:p.error('--atlas is required for analysis')
 result=LCM(a.atlas).analyze(text,options)
Path(a.output).write_text(json.dumps(result,ensure_ascii=False,allow_nan=False,indent=2)+'\n')

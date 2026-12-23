import argparse,json
from pathlib import Path
from . import LCM
p=argparse.ArgumentParser(description='LCM private frozen480 research candidate');p.add_argument('--atlas',required=True);p.add_argument('--input',required=True);p.add_argument('--options');p.add_argument('--output',required=True);a=p.parse_args();z=LCM(a.atlas).analyze(Path(a.input).read_text(),json.loads(Path(a.options).read_text()) if a.options else {});Path(a.output).write_text(json.dumps(z,allow_nan=False,indent=2)+'\n')

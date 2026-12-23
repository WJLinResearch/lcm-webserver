from pathlib import Path
import sys,json,hashlib,pickle,datetime,functools,os
PROJECT=Path(__file__).resolve().parents[2];P1=PROJECT/'preliminary_study_v1_20261202'
sys.path.insert(0,str(P1/'scripts'))
from study_common import bc,mr,lcm,ev,Adapter,compare,native,estimate,aggregate,rankfusion,sha
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1];D=ROOT/'data';R=ROOT/'results';C=ROOT/'config'
# Release adapter: removed import-time output-directory creation; scientific functions unchanged.
def load():
    o=pickle.loads((P1/'data/frozen_atlas_v1_profiles.pkl').read_bytes());a=pd.read_csv(P1/'results/frozen_preliminary_atlas_v1.csv',keep_default_na=False,dtype={'taxid':str});return o,a
def writejson(p,x):Path(p).write_text(json.dumps(x,ensure_ascii=False,indent=2,default=str))
def pin():
    paths=[P1/'results/frozen_preliminary_atlas_v1.csv',P1/'data/frozen_atlas_v1_profiles.pkl',P1/'config/final_model_before_external_outcomes.json',P1/'config/frozen_preliminary_production_config.json',C/'strengthening_prespecification.json'];dest=C/'input_freeze.json';v={str(p.relative_to(PROJECT)):sha(p) for p in paths}
    if dest.exists():assert json.loads(dest.read_text())['sha256']==v
    else:writejson(dest,dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),sha256=v,status='before new source retrieval outcomes;no method retuning'))

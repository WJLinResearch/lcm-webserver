from pathlib import Path
import os,sys,json,pickle,hashlib,datetime,functools,re
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1];PROJECT=ROOT.parent;D=ROOT/'data';R=ROOT/'results';C=ROOT/'config';MLC=PROJECT/'mlc_redesign_20261202';FM=PROJECT/'failure_modes_20261202';OLD=PROJECT/'breakthrough_20261202';LEGACY=PROJECT/'connectivity_map_20261201'
# Release adapter: removed import-time output-directory creation; scientific functions unchanged.
sys.path.insert(0,str(MLC/'scripts'))
from mlc_common import bc,mr,lcm,ev,native,compare,estimate
from matched import Adapter,parent_subset,mol_subset,role_pools,scale
from evaluate_redesign import aggregate,rankfusion
from enrichment import wtcs,signed_background
from reactions import score_reactions,REGISTRY
def load():return pickle.loads((OLD/'data/expanded_profiles_v3.pkl').read_bytes()),pd.read_csv(OLD/'results/updated_reference_registry_v3.csv',dtype={'taxid':str},keep_default_na=False)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def writejson(path,x):Path(path).write_text(json.dumps(x,ensure_ascii=False,indent=2,default=str))
def frozen(name,paths,status):
    x=dict(status=status,files={str(p.relative_to(PROJECT)):sha(p) for p in paths});p=C/name
    if p.exists():assert json.loads(p.read_text())['files']==x['files'],'Frozen scientific input changed: '+name
    else:x['utc']=datetime.datetime.now(datetime.timezone.utc).isoformat();writejson(p,x)
def ledger(task,status,evidence=None,blocker=''):
    p=C/'master_completion_ledger.json';d=json.loads(p.read_text())
    for x in d:
        if x['id']==task:x.update(status=status,evidence=evidence or [],blocker=blocker)
    writejson(p,d)

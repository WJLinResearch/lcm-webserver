from pathlib import Path
import os,sys,json,pickle,hashlib,datetime,re,functools,warnings
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1];PROJECT=ROOT.parent;OLD=PROJECT/'breakthrough_20261202';FM=PROJECT/'failure_modes_20261202';D=ROOT/'data';R=ROOT/'results';C=ROOT/'config'
# Release adapter: removed import-time output-directory creation; scientific functions unchanged.
sys.path.insert(0,str(OLD/'scripts'))
import breakthrough_common as bc
import module_retrieval as mr
lcm=bc.lcm;ev=bc.ev;native=bc.native;compare=bc.compare;estimate=bc.estimate
warnings.filterwarnings('ignore',category=RuntimeWarning)
def load():return pickle.loads((OLD/'data/expanded_profiles_v3.pkl').read_bytes()),pd.read_csv(OLD/'results/updated_reference_registry_v3.csv',dtype={'taxid':str},keep_default_na=False)
def pin(name,paths,status):
    out={str(p.relative_to(PROJECT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths};p=C/name
    if p.exists():assert json.loads(p.read_text())['sha256']==out,'Frozen input/config changed'
    else:p.write_text(json.dumps(dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),status=status,sha256=out),indent=2))
def safe_cos(x,y):
    n=np.linalg.norm(x)*np.linalg.norm(y);return float(np.dot(x,y)/n) if n>1e-14 else np.nan
def vec(keys,e,n=0):return dict(keys=tuple(keys),e=np.asarray(e,float),n_measurements=n)

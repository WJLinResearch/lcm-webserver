"""Fail-closed download of one immutable private RC3 numeric catalog object."""
import os,json,hashlib,tempfile
from pathlib import Path

def prepare_catalog():
 mode=os.environ.get('LCM_CATALOG_BACKEND','local')
 manifest=json.loads((Path(__file__).resolve().parents[1]/'packages/python/lcm_v1/version_manifest.json').read_text());expected=manifest['atlas_sha256']
 if mode=='local':
  p=Path(os.environ.get('LCM_ATLAS',''))
  if not p.is_file() or hashlib.sha256(p.read_bytes()).hexdigest()!=expected:raise RuntimeError('RC3 catalog unavailable or hash mismatch; analysis disabled')
  return p
 if mode!='gcs':raise RuntimeError('Unsupported catalog backend; analysis disabled')
 bucket=os.environ.get('LCM_CATALOG_BUCKET');key=os.environ.get('LCM_CATALOG_OBJECT');generation=os.environ.get('LCM_CATALOG_GENERATION')
 if not bucket or not key or not generation:raise RuntimeError('Pinned private catalog object/generation required; analysis disabled')
 from google.cloud import storage
 root=Path('/tmp/lcm-catalog');root.mkdir(mode=0o700,exist_ok=True);dest=root/'catalog.json.gz';fd,tmp=tempfile.mkstemp(dir=root,suffix='.tmp');os.close(fd)
 try:
  blob=storage.Client().bucket(bucket).blob(key);blob.reload(timeout=30)
  if int(blob.generation)!=int(generation):raise RuntimeError('Catalog generation mismatch; analysis disabled')
  blob.download_to_filename(tmp,if_generation_match=int(generation),timeout=120)
  if hashlib.sha256(Path(tmp).read_bytes()).hexdigest()!=expected:raise RuntimeError('RC3 catalog hash mismatch; analysis disabled')
  os.chmod(tmp,0o600);os.replace(tmp,dest);os.environ['LCM_ATLAS']=str(dest);return dest
 except Exception:
  # No fall back to old catalog, cached image asset, or example data.
  raise RuntimeError('Pinned RC3 private catalog could not be verified; analysis disabled') from None
 finally:
  if Path(tmp).exists():Path(tmp).unlink()

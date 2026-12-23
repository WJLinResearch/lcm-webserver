"""Transparent numeric interchange; never deserialize Python pickle from public input."""
import json,gzip,math
from pathlib import Path
import numpy as np

def encode(x):
 if isinstance(x,np.ndarray):return {'__array__':encode(x.tolist()),'dtype':str(x.dtype)}
 if isinstance(x,np.generic):return encode(x.item())
 if isinstance(x,float) and not math.isfinite(x):return {'__float__':str(x)}
 if isinstance(x,tuple):return {'__tuple__':[encode(y) for y in x]}
 if isinstance(x,list):return [encode(y) for y in x]
 if isinstance(x,dict):
  if all(isinstance(k,str) for k in x):return {k:encode(v) for k,v in x.items()}
  return {'__mapping__':[[encode(k),encode(v)] for k,v in x.items()]}
 return x

def decode(x):
 if isinstance(x,list):return [decode(y) for y in x]
 if isinstance(x,dict):
  if '__array__' in x:return np.array(decode(x['__array__']),dtype=x['dtype'])
  if '__tuple__' in x:return tuple(decode(y) for y in x['__tuple__'])
  if '__mapping__' in x:return {decode(k):decode(v) for k,v in x['__mapping__']}
  if '__float__' in x:return float(x['__float__'])
  return {k:decode(v) for k,v in x.items()}
 return x

def save(path,x):
 path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
 with path.open('wb') as stream:
  with gzip.GzipFile(filename='',fileobj=stream,mode='wb',mtime=0) as f:f.write(json.dumps(encode(x),allow_nan=False,separators=(',',':')).encode())

def load(path):
 with gzip.open(path,'rt') as f:return decode(json.load(f))

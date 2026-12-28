"""Bounded, process-local memoization of immutable private Atlas views only.

The original engine builds every value. Upload objects and QC resamples are
never retained here; no raw catalog or cache is added to public API responses.
Caller holds the existing scientific-engine lock.
"""
import collections,copy,sys

def bytes_used(value,seen=None):
 seen=set() if seen is None else seen
 if id(value) in seen:return 0
 seen.add(id(value));size=sys.getsizeof(value)
 if hasattr(value,'nbytes'):return size+int(value.nbytes)
 if isinstance(value,dict):return size+sum(bytes_used(k,seen)+bytes_used(v,seen) for k,v in value.items())
 if isinstance(value,(list,tuple)):return size+sum(bytes_used(v,seen) for v in value)
 return size

class ReferenceViews:
 def __init__(self,model,max_bytes=32*1024*1024):
  self.profiles={id(r['profile']):(r['id'],r['profile']) for r in model.records}
  self.atlas_sha256=model.version['atlas_sha256'];self.max_bytes=max_bytes;self.bytes=0;self.items=collections.OrderedDict();self.hits=0;self.misses=0
 def get(self,profile,base,mode,builder):
  known=self.profiles.get(id(profile))
  if known is None or known[1] is not profile:return builder(profile,base,mode)
  key=(known[0],base,mode)
  if key in self.items:
   self.hits+=1;self.items.move_to_end(key);return copy.deepcopy(self.items[key][0])
  self.misses+=1;value=builder(profile,base,mode);stored=copy.deepcopy(value);size=bytes_used(stored)+bytes_used(key)
  if size<=self.max_bytes:
   while self.items and self.bytes+size>self.max_bytes:
    _,(_,old_size)=self.items.popitem(last=False);self.bytes-=old_size
   self.items[key]=(stored,size);self.bytes+=size
  return value

def for_model(model):
 cache=getattr(model,'_website_reference_views',None)
 if cache is None or cache.atlas_sha256!=model.version['atlas_sha256']:
  cache=ReferenceViews(model);model._website_reference_views=cache
 return cache

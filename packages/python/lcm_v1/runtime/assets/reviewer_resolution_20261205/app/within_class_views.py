"""Existing four views with a valid D route for declared class molar fractions.

Class-specific fractions can be reclosed inside their own class, including on a
shared pool. Their unavailable cross-class scale never supports B or C.
"""
import numpy as np
from biochemical_views import views as original_views,effect,cls,good
CLASS_FRACTION='species_specific_normalization:verified_class_molar_fraction'
def views(o,keys=None):
 ans=original_views(o,keys)
 if o.get('summary_only') or o.get('quantification')!=CLASS_FRACTION:return ans
 z={k:np.asarray(v) for k,v in o.get('parents',{}).items() if (keys is None or k in keys) and good(v)};d={}
 for c in sorted({cls(k) for k in z}):
  pool={k:v for k,v in z.items() if cls(k)==c}
  if len(pool)>=2:
   denominator=np.sum(list(pool.values()),axis=0)
   d.update({k:effect(v/denominator,o) for k,v in pool.items()})
 ans['D']=d
 return ans

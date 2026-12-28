"""Compatibility projection; all annotation now comes from Goslin contract."""
from functools import lru_cache
from .canonical_annotations import parse_lipid_name,legacy_projection,properties
CHAIN_COUNTS={'CL':4,'MLCL':3,'DLCL':2,'BMP':2,'MG':1,'DG':2,'TG':3,'MGDG':2,'DGDG':2,'SQDG':2,'LGMG':1,'MGMG':1,'DGMG':1,'CAR':1,'FA':1,'NAE':1,'WE':2,'ST':0,'SPB':1,'SPBP':1}
_legacy=None
def configure(legacy):
    # Kept solely for historical regression and audit. annotate never calls it.
    global _legacy
    if _legacy is None:_legacy=legacy

def annotate(name,source_policy=None):return legacy_projection(parse_lipid_name(name,source_policy))
@lru_cache(maxsize=100000)
def goslin(name):return parse_lipid_name(name)

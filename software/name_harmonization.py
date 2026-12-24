"""Deterministic upload spelling adapter; frozen scientific parser stays unchanged."""
from pathlib import Path
import importlib.util,unicodedata
from lcm_v1.core import pc
import lcm_v1.core as core
spec=importlib.util.spec_from_file_location('_lcm_standard_names',Path(core.__file__).parent/'runtime/assets/deployment/lipid_names.py')
standard=importlib.util.module_from_spec(spec);spec.loader.exec_module(standard)

def normalize_name(value):
 name=str(value).strip();ann=pc.old.engine.annotate(name)
 if ann is not None:return dict(name_status='as supplied',canonical=name,annotation=ann,parser_note='Accepted by the frozen LCM parser; original spelling preserved')
 if len(name)>512:return dict(name_status='unrecognized',canonical=None,annotation=None,parser_note='Name exceeds the supported length')
 text=unicodedata.normalize('NFKC',name).replace('−','-').replace('–','-').strip()
 result=standard._parse_name(text)
 if result['status']!='parsed':return dict(name_status='unrecognized',canonical=None,annotation=None,parser_note=result['reason'])
 for candidate in dict.fromkeys([result.get('normalized'),result.get('molecular'),result.get('species') if result.get('parsed_level')=='SPECIES' else None]):
  if not candidate:continue
  a=pc.old.engine.annotate(candidate)
  if a is None:continue
  parent=standard._parse_name(a['key'])
  if parent.get('species')!=result.get('species'):continue
  return dict(name_status='standardized',canonical=candidate,annotation=a,parser_note='Goslin 2.2.5 grammar canonicalization; parent chemical composition verified; no numerical change or inferred chains',grammar=result.get('grammar'),parsed_level=result.get('parsed_level'))
 return dict(name_status='recognized, unsupported',canonical=result.get('normalized'),annotation=None,parser_note='Valid lipid syntax, but this structure/class is outside the frozen RC3 matching representation',grammar=result.get('grammar'),parsed_level=result.get('parsed_level'))

def clear_name_cache():standard._parse_name.cache_clear()

"""Presentation adapter to the shared canonical annotation contract."""
from lcm_v1.runtime.canonical_annotations import parse_lipid_name,legacy_projection

def normalize_name(value):
 a=parse_lipid_name(value)
 return dict(name_status={'recognized':'as supplied','normalized':'standardized'}.get(a['parsing_status'],a['parsing_status']),canonical=a['canonical_identity'],annotation=legacy_projection(a),canonical_annotation=a,parser_note=a['reason_code'],grammar=a['parser_grammar'],parsed_level=a['structural_resolution'])
def clear_name_cache():pass

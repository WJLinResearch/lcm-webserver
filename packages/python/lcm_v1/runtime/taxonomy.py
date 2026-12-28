"""Versioned exact analysis classes, with separate LIPID MAPS ancestors.

Goslin registry entries may denote a compound, headgroup variant or class.
Only this crosswalk decides analysis-class membership; ancestor categories
are metadata and are never counted again as aggregation features.
"""
import re
from pygoslin.domain.LipidClass import all_lipids

VERSION = 'lcm-taxonomy-1.1.0-dev-3'
CLASS_ALIASES = {'MMPE': 'PE-NMe', 'DMPE': 'PE-NMe2', 'MLCL': 'LCL'}


def classify(registry, glycan_headgroup=None):
    name = registry['name']
    match = re.search(r'\[([A-Z]{2}\d+)\]', registry['description'])
    lm = match[1] if match else None
    subclass = name
    exact = CLASS_ALIASES.get(glycan_headgroup or name, glycan_headgroup or name)
    if lm and lm.startswith('ST04'):
        exact = 'Bile acids and derivatives'
    elif lm == 'ST0102':
        exact = 'Steryl esters'
    elif lm=='ST0502':
        exact = 'Sterol sulfates'
    elif registry['category'].name == 'ST' and name.startswith('ST '):
        exact = 'ST'  # backbone/oxygen composition belongs to identity/subclass.
    elif name == 'LTC4':
        exact = 'Eicosanoids'; lm = 'FA03'
    elif lm == 'SP0204' or name == 'ACer':
        exact = 'ACer'
    if glycan_headgroup:
        explicit = next((t for t in all_lipids if t['name'] == glycan_headgroup), None)
        if explicit:
            specific = re.search(r'\[([A-Z]{2}\d+)\]', explicit['description'])
            lm = specific[1] if specific else None
        elif registry['name']=='Cer':
            # A composition-only sugar headgroup is not plain ceramide, and
            # does not establish a specific glycan sequence or LM subclass.
            lm=None
        if glycan_headgroup in {'GM1','GM2','GM3','GM4','GD1','GD1a','GD1b','GD2','GD3','GT1a','GT1b','GT3','GQ1b','Fuc-GM1','Fuc-GD1b'}:
            lm='SP0601'
        elif any(label in glycan_headgroup for label in ('NeuAc','NeuGc','KDN')):
            lm='SP06'  # acid glycan composition; no sequence/subclass inferred.
        subclass = glycan_headgroup
    return {'lipid_class': exact, 'lipid_subclass': subclass,
            'lipidmaps_class_id': lm, 'lipid_main_class_id': lm[:4] if lm else None,
            'analysis_class_id': 'LCM:' + exact,
            'ancestor_aggregation': False, 'taxonomy_version': VERSION}


def class_registry():
    return [{'goslin_internal_index': i, 'goslin_name': t['name'],
             'category': t['category'].name, 'definition': t['description'],
             'synonyms': t.get('synonyms', []), **classify(t)}
            for i, t in enumerate(all_lipids) if t['name'] != 'UNDEFINED']

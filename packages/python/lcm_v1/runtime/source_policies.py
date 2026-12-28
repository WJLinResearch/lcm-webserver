"""Documented source limitations override a generic unit spelling.

These are source-method adapters, never profile or retrieval-result patches.
The NSC calibrated uM assays support same-parent recovery but do not establish
cross-class comparability of all median-normalized channels.
"""
import re
def author_row_exclusion(study,label,annotation=None):
    if re.search(r'\+D\d|D7|D9|_d7|\(d\)7|\(d7\)|\(s\)|\(IS\)',str(label),re.I):return 'source isotope/internal standard'
    if study=='ST005195' and str((annotation or {}).get('QC_Status','')).lower()!='pass':return 'original ABHD2 author QC_Status not PASS'
    return ''

def quantity_policy(source,scale,unit,evidence=None):
 e=dict(evidence or {})
 if source in ['ruiz_scd_2022','ruiz_acsl1_2019']:
  return 'species_specific_normalization:within_class_mol_composition',e
 if source in ['neural_nsc_2026','PR002588']:
  if str(unit).strip().replace('μ','u').replace('µ','u')=='uM':e['verified_same_parent_amounts']=True
  e['verified_semquant_pooling']=False;e['verified_semquant_percentage']=False
  return 'relative_intensity_proxy',e
 if source=='cabukusta_ltp_2024':
  # Cached primary Methods: 54 deuterated standards; individual concentrations
  # calculated after respective-standard correction. The fixed panel is then
  # normalized by one sample total. Same-parent sums remain legitimate even
  # without asserting the absolute unit or between-class calibration here.
  e.update(verified_same_parent_amounts=True,verified_semquant_pooling=False,verified_semquant_percentage=False,
           source_evidence='cached cabukusta_ltp_2024.xml Methods: comprehensive quantitative shotgun lipidomics; 54 deuterated internal standards; individual concentrations after respective-standard correction',scope='same parent only; no new cross-class or percentage permission')
  return 'relative_intensity_proxy',e
 return scale,e

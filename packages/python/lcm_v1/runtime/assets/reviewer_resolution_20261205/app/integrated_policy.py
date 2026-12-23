import numpy as np,pandas as pd
from scipy.stats import rankdata
"""Metadata-defined routes for lipid response estimands, independent of target labels.

The same-amount route retains frozen cosine. The relative route is the already
evaluated common-panel centered cosine (Pearson); no new fitted metric or threshold.
All other comparisons are explicitly exploratory, not abundance-equivalent.
"""
def estimand(o):
 q=str(o.get('quantification',''));u=str(o.get('unit','')).lower().replace(' ','');s=str(o.get('source',''))
 if o.get('summary_only'):
  if 'TIC' in str(o.get('unit','')) or s=='lipogrid_2026':return dict(category='transformed_summary',denominator='TIC_then_run_adjustment_then_pseudocount',scalar_log_offset=False,reason='Nonlinear pseudocount response cannot be reversed from summary')
  declared=o.get('declared_summary_estimand')
  if declared=='mean_log_difference' and o.get('declared_original_quantification') in ['molar_quantity','molar_composition']:
   base=dict(o,summary_only=False,quantification=o['declared_original_quantification'],unit=o.get('declared_original_unit','unknown'));v=estimand(base);v['reason']='Explicitly declared original summary estimand; valid S1 response comparison, not reconstruction of aggregate abundance pools';return v
  return dict(category='summary_unknown',denominator='author_definition_not_fully_specified',scalar_log_offset=False,reason='No reconstructed common quantitative pool; unknown normalization is not assumed compatible')
 if q=='molar_quantity':
  den='protein' if 'protein' in u else 'DNA' if 'dna' in u else 'dry_tissue_mass' if 'drytissue' in u else 'wet_tissue_mass' if 'wettissue' in u or '/gbrain' in u else 'unspecified_mass' if '/mg' in u or '/ug' in u else 'unspecified'
  return dict(category='molar_amount',denominator=den,scalar_log_offset=True,reason='Quantitative abundance; normalization denominator retained')
 if s=='tofa_huh7_2019' or 'within-class' in u or 'within_class' in q or 'classpercent' in u:
  return dict(category='within_class_composition',denominator='class_specific_total',scalar_log_offset=False,reason='Global centering does not remove different offsets for each class; use supported within-carrier evidence')
 if q=='molar_composition' or 'mol%' in u:
  return dict(category='molar_composition',denominator='source_measured_total',scalar_log_offset=True,reason='Molar fractions depend on measured denominator; compare common-panel relative remodeling')
 if q.startswith('species_specific_normalization') or q=='class_specific_relative_quantity':
  return dict(category='feature_or_class_scaled',denominator='feature_or_class_control_scale',scalar_log_offset=False,reason='Baseline pool weights unavailable; no synthetic quantitative aggregation')
 if q=='relative_intensity_proxy':
  explicit=o.get('documented_scalar_normalization');scalar=s in ['cabukusta_ltp_2024','hela_drugs_2019','neural_nsc_2026'] or explicit in ['sample_total','sample_median']
  return dict(category='relative_intensity',denominator=explicit or {'cabukusta_ltp_2024':'LCM_fixed_panel_total','hela_drugs_2019':'total_peak_area','neural_nsc_2026':'sample_median'}.get(s,'incompletely_specified'),scalar_log_offset=scalar,reason='Only a documented sample-wide multiplicative denominator is removable by common-panel centering; class response factors must be constant across conditions')
 return dict(category='unknown',denominator='unknown',scalar_log_offset=False,reason='Quantification semantics not established')

def pair_policy(q,r):
 a,b=estimand(q),estimand(r)
 amount=a['category']==b['category']=='molar_amount' and a['denominator']==b['denominator'] and a['denominator'] not in ['unspecified','unspecified_mass']
 relative=bool(a['scalar_log_offset'] and b['scalar_log_offset'])
 return dict(compatible_abundance=bool(amount),relative_remodeling=relative,exploratory_only=not(amount or relative),query_estimand=a['category'],reference_estimand=b['category'],query_denominator=a['denominator'],reference_denominator=b['denominator'],abundance_rule='same known molar-amount normalization denominator' if amount else 'no asserted abundance equivalence',relative_rule='common-panel centering removes one scalar log offset, subject to stable feature response factors' if relative else 'no whole-panel offset correction justified from current metadata',classification_does_not_use_target=True)

def route_scores(result,query,records):
 byid={r['id']:r['profile'] for r in records};p=result['profiles'].copy();features=result['paired_features'];rows=[];policy=[]
 for z in p.itertuples():
  ref=byid[z.reference_id];rule=pair_policy(query,ref);f=features[features.reference_id.eq(z.reference_id)];relative=np.nan
  if rule['relative_remodeling'] and np.isfinite(z.Species) and len(f)>=15:
   x=f.query_log2FC.to_numpy();y=f.reference_log2FC.to_numpy();x=x-x.mean();y=y-y.mean();den=np.linalg.norm(x)*np.linalg.norm(y)
   if den>0:relative=float(x@y/den)
  rows.append(dict(reference_id=z.reference_id,reference_target=z.reference_target,source=z.source,compatible_abundance=z.Species if rule['compatible_abundance'] else np.nan,relative_remodeling=relative,shared_lipids=z.shared_lipids,query_coverage=z.query_coverage,reference_coverage=z.reference_coverage))
  policy.append(dict(reference_id=z.reference_id,reference_target=z.reference_target,source=z.source,**rule))
 pp=pd.DataFrame(rows);out=[]
 for route in ['compatible_abundance','relative_remodeling']:
  agg=pp.groupby(['reference_target','source'])[route].mean().groupby('reference_target').mean();good=np.isfinite(agg);rk=pd.Series(np.nan,index=agg.index);rk.loc[good]=rankdata(-agg[good],method='average');inv=pd.Series(np.nan,index=agg.index);neg=good&(agg<0)
  if neg.any():inv.loc[neg]=rankdata(agg[neg],method='average')
  for t,s in agg.items():out.append(dict(query_id=query['id'],route=route,reference_target=t,score=float(s),rank=float(rk[t]),inverse_rank=float(inv[t]),scorable=bool(np.isfinite(s)),positive_evidence=bool(s>0),inverse_evidence=bool(s<0),independent_sources=int(pp[(pp.reference_target.eq(t))&pp[route].notna()].source.nunique())))
 return dict(compatibility=pd.DataFrame(policy),route_profiles=pp,compatible_rankings=pd.DataFrame(out))

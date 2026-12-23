"""Limited multisource control diagnostic, separate from rank and identity."""
from pathlib import Path
import numpy as np,pandas as pd
def assess(active,opts,query_source,root):
 path=Path(root)/'tables/multisource_control_source_units.csv'
 supported=not opts.get('taxid') and opts.get('reference_layer','genetic')=='genetic' and opts.get('subset','Extended')=='Extended' and opts.get('view','A')=='A' and opts.get('route','original_exploratory')=='original_exploratory'
 if not supported or not path.exists():return dict(status='not_assessed',message='No control-background calibration is established for this selected comparison route.',target_probability=False)
 d=pd.read_csv(path);d=d[d.source!=query_source]
 if len(d)<3:return dict(status='insufficient_control_sources',message='No source-disjoint background assessment is available.',target_probability=False)
 pos=float(np.quantile(d.source_max,.95));neg=float(np.quantile(d.source_min,.05));s=active.loc[active.scorable,'score'].dropna()
 exceed_pos=bool(len(s) and s.max()>pos);exceed_neg=bool(len(s) and s.min()<neg)
 msg='A connection exceeds the evaluated control background; target identity remains unconfirmed.' if exceed_pos or exceed_neg else 'No connection exceeds the evaluated control background. Rankings remain exploratory.'
 return dict(status='descriptive_multisource_control_diagnostic',message=msg,control_source_families=len(d),positive_background_threshold=pos,inverse_background_threshold=neg,positive_exceedance=exceed_pos,inverse_exceedance=exceed_neg,source_disjoint=True,target_probability=False,limitation='Dependent partitions reduced to one maximum/minimum per source;limited contexts and unmatched panels;not a calibrated significance test or proof of target absence')

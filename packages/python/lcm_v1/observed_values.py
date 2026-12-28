"""Candidate estimates from observed positive sample quantities.

This module is not connected to the production matching or QC pipeline. It
provides per-input-row response estimates and an audit for a proposed input
policy. Rows must still pass lipid naming, measurement pooling, and fingerprint
requirements before use in matching. No missing or zero value is imputed.
"""
import math
import numpy as np
import pandas as pd


def observed_responses(df, controls, treatments, minimum_valid_fraction=.6,
                       minimum_observations=1):
    """Estimate mean-log differences using each group's available quantities.

    The candidate default requires 60% valid observations separately in each
    group. A positive finite quantity is usable; zeros, negatives and missing
    values remain distinct audit categories. The sample count floor of one
    permits a descriptive response, not a claim of estimable biological variance.
    Original values, indices, and row identities are never changed or combined.
    """
    if not 0 < minimum_valid_fraction <= 1:
        raise ValueError('minimum_valid_fraction must be greater than 0 and at most 1')
    if not isinstance(minimum_observations, int) or minimum_observations < 1:
        raise ValueError('minimum_observations must be a positive integer')
    controls, treatments = list(controls), list(treatments)
    if not controls or not treatments:
        raise ValueError('Both sample groups must contain at least one sample')
    if len(set(controls)) != len(controls) or len(set(treatments)) != len(treatments):
        raise ValueError('Sample groups cannot contain duplicate columns')
    if set(controls) & set(treatments):
        raise ValueError('Control and treatment samples cannot overlap')
    if not df.columns.is_unique or any(c not in df for c in controls+treatments):
        raise ValueError('Sample columns must be present and unambiguous')
    lipid_column = next((c for c in df if str(c).strip().lower() in ('lipid','lipid_name')), None)
    if lipid_column is None:
        raise ValueError('A lipid column is required')

    def group(values):
        x = pd.to_numeric(values, errors='coerce').to_numpy(dtype=float)
        finite = np.isfinite(x)
        valid = finite & (x > 0)
        required = max(minimum_observations, math.ceil(minimum_valid_fraction*len(x)-1e-12))
        n = int(valid.sum())
        return dict(total=len(x), valid=n, required=required, valid_fraction=n/len(x),
                    missing_or_nonfinite=int((~finite).sum()),
                    zero=int((finite & (x==0)).sum()),
                    negative=int((finite & (x<0)).sum()),
                    mean_log2=float(np.log2(x[valid]).mean()) if n else None)

    output=[]
    for position, (original_index, row) in enumerate(df.iterrows()):
        c, t = group(row[controls]), group(row[treatments])
        retained = c['valid'] >= c['required'] and t['valid'] >= t['required']
        reasons=[]
        if c['valid'] < c['required']:reasons.append('control_below_required_valid_count')
        if t['valid'] < t['required']:reasons.append('treatment_below_required_valid_count')
        warnings=[]
        if c['valid'] < c['total'] or t['valid'] < t['total']:
            warnings.append('Estimated from observed positive values; detection-dependent missingness can bias this estimate')
        if min(c['valid'],t['valid']) < 3:
            warnings.append('Fewer than three usable observations in at least one group; quality requires separate assessment')
        output.append(dict(input_row=position+2,original_index=original_index,
                           original_lipid=row[lipid_column],
                           status='retained' if retained else 'excluded',
                           reason=';'.join(reasons),
                           log2FC=t['mean_log2']-c['mean_log2'] if retained else None,
                           control=c,treatment=t,warnings=warnings,
                           detection_pattern_preserved=bool(c['valid']==0 or t['valid']==0),
                           imputed_values=0))
    return output

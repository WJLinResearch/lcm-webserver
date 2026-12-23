"""Composition response comparisons on original and matched measurement pools."""
from collections import Counter

import numpy as np

FINGERPRINTS = ('S1', 'S2', 'C1', 'F1', 'A1')
FAMILIES = {'S1':'parent', 'S2':'molecular', 'C1':'parent', 'F1':'molecular', 'A1':'carrier'}
MODES = ('study', 'matched')


def weighted_cosine(left, right, keys, fingerprint):
    weight = np.ones(len(keys))
    if fingerprint == 'A1':
        counts = Counter(key.split('|')[0] for key in keys)
        weight = np.array([1 / counts[key.split('|')[0]] for key in keys])
    denominator = np.sqrt(np.sum(weight * left * left) * np.sum(weight * right * right))
    if denominator <= 1e-14:
        return None, 'zero_composition_response'
    return float(np.clip(np.sum(weight * left * right) / denominator, -1, 1)), 'eligible'


def original_pool(profile, native, fingerprint):
    if fingerprint in ('S1', 'S2', 'C1'):
        quantities = list(profile.get('parents', {}).values())
        if not quantities:
            return None, 0
        return np.sum(quantities, axis=0), len(quantities)
    # Full carrier-specific pool retains partial explicit acyl roles where supported.
    vector = native.get('A1' if fingerprint == 'A1' else 'F1')
    if not vector or vector.get('z') is None:
        return None, 0
    return np.exp2(vector['z']).sum(axis=1), len(vector['keys'])


def profile_compositions(view, keys, profile, native, fingerprint):
    if not view or view.get('z') is None or profile.get('summary_only'):
        return None, 'baseline_quantities_unavailable'
    from cb_common import lcm
    if not lcm.pool_ok(profile):
        return None, 'molar_pool_unavailable'
    lookup = {key:i for i,key in enumerate(view['keys'])}
    z = view['z'][:, [lookup[key] for key in keys]]
    count = profile.get('nq')
    if not count or len(z) <= count or not np.isfinite(z).all():
        return None, 'sample_groups_unavailable'
    x = np.exp2(z)
    full, full_count = original_pool(profile, native, fingerprint)
    if full is None or len(full) != len(z) or not np.isfinite(full).all() or np.any(full <= 0):
        return None, 'original_pool_unavailable'
    matched = x.sum(axis=1)
    output = {}
    for mode, total in [('study', full), ('matched', matched)]:
        if np.any(total <= 0):
            return None, 'nonpositive_pool'
        log_share = z - np.log2(total[:, None])
        response = log_share[:count].mean(axis=0) - log_share[count:].mean(axis=0)
        shares = 100 * x / total[:, None]
        output[mode] = (response, shares[count:].mean(axis=0), shares[:count].mean(axis=0))
    output['original_features'] = full_count
    return output, 'eligible'


def compare_compositions(adapter, panels, i, j, fingerprint):
    from cb_common import lcm
    a, b = panels[FAMILIES[fingerprint]]
    a, b = a.get(fingerprint), b.get(fingerprint)
    unavailable = {mode: {'score':None, 'status':'missing_measurement'} for mode in MODES}
    if not a or not b:
        return {'shared_features':0, 'modes':unavailable, 'features':[]}
    keys = sorted(set(a['keys']) & set(b['keys']))
    support = len(keys)
    if support < lcm.MIN[fingerprint]:
        return {'shared_features':support, 'modes':{mode:{'score':None,'status':'insufficient_features'} for mode in MODES}, 'features':[]}
    left, left_status = profile_compositions(a, keys, adapter.objects[i], adapter.natives[i], fingerprint)
    right, right_status = profile_compositions(b, keys, adapter.objects[j], adapter.natives[j], fingerprint)
    if left is None or right is None:
        reason = left_status if left is None else right_status
        return {'shared_features':support,'modes':{mode:{'score':None,'status':reason} for mode in MODES},'features':[]}
    modes = {}
    for mode in MODES:
        score, status = weighted_cosine(left[mode][0], right[mode][0], keys, fingerprint)
        modes[mode] = {'score':score,'status':status}
    features = []
    for position, key in enumerate(keys):
        # Raw percentage and response values retain independent study/matched denominators.
        features.append([key, *[float(source[mode][0][position]) for mode in MODES for source in (left,right)],
                         *[float(source[mode][group][position]) for mode in MODES for source in (left,right) for group in (1,2)]])
    return {'shared_features':support,'modes':modes,'features':features,
            'original_pool_features':[left['original_features'], right['original_features']]}


def attach_composition_result(result, query, model, options):
    """Attach optional upload composition scores using the same pairwise engine."""
    if options.get('chain_config'):
        from deployment.chain_composition import attach_grouped_result
        return attach_grouped_result(result, query, model, options)
    mode = options.get('similarity_mode', 'abundance')
    if mode == 'abundance':
        return result
    if mode not in MODES:
        raise ValueError('Unknown similarity mode')
    fingerprint = options.get('fingerprint', 'S1')
    if fingerprint not in FINGERPRINTS:
        raise ValueError('Composition scoring supports the five main fingerprint methods')
    import pandas as pd
    from cb_common import FullAdapter
    from deployment.fingerprint_pair import pair_views
    by_id = {record['id']:record for record in model.records}
    refs = [by_id[key] for key in result['tables']['profiles'].reference_id]
    adapter = FullAdapter([query, *(record['profile'] for record in refs)])
    scores, features = [], []
    policy = {'Replication-supported':'Core','Peer-reviewed':'Extended'}.get(options.get('subset','Extended'), options.get('subset','Extended'))
    for j, record in enumerate(refs, 1):
        detail = compare_compositions(adapter, pair_views(adapter,0,j), 0,j,fingerprint)
        selected = dict(detail['modes'][mode])
        if fingerprint not in record['fingerprints'].get(policy, []):
            selected = {'score':None,'status':'reference_QC'}
        scores.append(dict(reference_id=record['id'],target=record['target'],source=record['source'],
                           shared_features=detail['shared_features'],**selected))
        if selected['score'] is not None:
            indices = (1,2) if mode == 'study' else (3,4)
            features.extend(dict(reference_id=record['id'],fingerprint=fingerprint,feature=row[0],
                query_response=row[indices[0]],reference_response_or_kernel_projection=row[indices[1]])
                for row in detail['features'])
    for name in ('positive','inverse','all_rankings','all_frozen_method_rankings',
                 'all_fingerprint_rankings','all_fingerprint_profile_scores','source_score_contributions'):
        if name in result['tables']:
            result['tables'][name] = result['tables'][name].assign(similarity_mode='abundance')
    table = pd.DataFrame(scores).assign(similarity_mode=mode)
    source = table.dropna(subset=['score']).groupby(['target','source']).agg(
        score=('score','mean'),shared_features=('shared_features','mean'),eligible_references=('score','size'))
    ranked = source.groupby(level=0).agg(score=('score','mean'),shared_features=('shared_features','mean'),
        eligible_references=('eligible_references','sum'),eligible_sources=('score','size'))
    ranked = ranked.reindex(sorted({r['target'] for r in refs})).rename_axis('target').reset_index()
    ranked['fingerprint'] = fingerprint
    ranked['similarity_mode'] = mode
    ranked['rank_positive'] = ranked.score.rank(method='average',ascending=False)
    ranked['rank_inverse'] = ranked.score.where(ranked.score<0).rank(method='average')
    for column in ('eligible_references','eligible_sources'):
        ranked[column] = ranked[column].fillna(0).astype(int)
    result['tables']['composition_profile_scores'] = table
    result['tables']['composition_source_scores'] = source.reset_index().assign(similarity_mode=mode)
    result['tables']['selected_fingerprint_validation'] = pd.DataFrame([dict(
        fingerprint=fingerprint,similarity_mode=mode,validation_status='not_benchmarked')])
    result['tables']['selected_fingerprint_ranking'] = ranked.sort_values(['rank_positive','target'],na_position='last')
    result['tables']['selected_fingerprint_feature_contributions'] = pd.DataFrame(features,columns=[
        'reference_id','fingerprint','feature','query_response','reference_response_or_kernel_projection'])
    result['audit']['abundance_validation_scope'] = result['audit'].get('fingerprint_validation_scope')
    result['audit']['fingerprint_validation_scope'] = 'Selected composition mode has not been benchmarked'
    result['audit']['historical_output_scope'] = 'Frozen-method tables and all-fingerprint summaries retain abundance scoring'
    result['audit']['similarity_mode'] = mode
    result['audit']['selected_mode_finite_candidates'] = int(ranked.score.notna().sum())
    result['audit']['composition_scoring'] = 'Mean sample log2 Percentage response; original or pairwise common pool; cosine'
    return result

"""Optional grouped-chain comparisons. Frozen fingerprint/benchmark code is unchanged.

Pool amounts before calculating responses. Sum annotations never imply resolved chains.
Three or five shared coordinates are exploratory display rules, not validated cutoffs.
"""
from collections import Counter, defaultdict
import re
import numpy as np
from lcm_v1.runtime.observed_math import quantity_coverage,estimate
from lcm_v1.runtime.expanded_names import CHAIN_COUNTS
from lcm_v1.runtime.observed_sum import observed_sum,member_coverage

VERSION = 'chain-composition-3-observed-sum-1'
CONFIGS = tuple(f'{level}-{scope}-{group}' for level in ('sum','individual')
                for scope in ('pooled','class') for group in ('composition','length','bonds'))
MODES = ('abundance','study','matched')
COUNTS = {'PC':2,'PE':2,'PI':2,'PS':2,'PG':2,'PA':2,'DG':2,'TG':3,
          'LPC':1,'LPE':1,'LPI':1,'LPS':1,'LPG':1,'LPA':1,'CE':1,'FA':1}
SPHINGO = {'Cer','HexCer','Hex2Cer','SM'}
COUNTS.update(CHAIN_COUNTS)


def minimum(config):
    return 5 if config.endswith('-composition') else 3


def sum_feature(parent, scope, group):
    from cb_common import lcm
    p = lcm.properties(parent)
    cls = p.get('class')
    c, d = p.get('carbon'), p.get('db')
    if not p.get('chain_count') and not p.get('sphingoid') and cls not in COUNTS and cls not in SPHINGO:
        return None
    if cls in COUNTS and COUNTS[cls]==0:
        return None
    if c is None or d is None or not np.isfinite(c) or not np.isfinite(d):
        return None
    value = f'{c}:{d}' if group == 'composition' else f'C{c}' if group == 'length' else f'Double Bond Number {d}'
    # Scalar grouping is deliberately by this scalar alone, optionally within class.
    # Sphingolipid totals include the base; no fixed base is ever subtracted.
    if group != 'composition':
        return (cls+'|' if scope == 'class' else '')+value
    # Joint compositions retain structural namespaces. Ether totals include the
    # reported alkyl/alkenyl contribution, not inferred fatty-acyl assignments.
    scaffold = 'Sphingolipid total' if cls in SPHINGO or p.get('sphingoid') else f'{COUNTS[cls]}-chain total' if cls in COUNTS else f"{p['chain_count']}-chain total" if p.get('chain_count') else cls+' total'
    if p.get('linkage'):
        scaffold += ' '+p['linkage']
    if p.get('oxygen'):
        scaffold += ' O'+str(p['oxygen'])
    return (cls+'|' if scope == 'class' else '')+scaffold+' · '+value


def build_view(profile, native, config):
    from cb_common import lcm
    level, scope, group = config.split('-')
    if profile.get('summary_only') or not profile.get('nq') or not profile.get('nc'):
        return {'status':'baseline_quantities_unavailable'}
    if not lcm.pool_ok(profile):
        return {'status':'molar_pool_unavailable'}
    amounts, members = {}, defaultdict(list)
    contributors=defaultdict(list)
    if level == 'sum':
        for key, quantity in profile.get('parents',{}).items():
            feature = sum_feature(key,scope,group)
            if feature is None:
                continue
            x = np.asarray(quantity,dtype=float)
            if not quantity_coverage(x,profile)[0]:
                continue
            contributors[feature].append(x)
            members[feature].append(key)
    else:
        vector = native.get('A1')
        if not vector or vector.get('z') is None:
            return {'status':'original_pool_unavailable'}
        source = np.exp2(vector['z'])
        for position,key in enumerate(vector['keys']):
            cls, chain = key.split('|',1)
            match = re.fullmatch(r'(\d+):(\d+)',chain)
            if not match:
                continue
            c,d = map(int,match.groups())
            value = chain if group == 'composition' else f'C{c}' if group == 'length' else f'Double Bond Number {d}'
            feature = (cls+'|' if scope == 'class' else '')+value
            contributors[feature].append(source[:,position])
            members[feature].append(key)
    amounts={k:observed_sum(v,axis=0) for k,v in contributors.items()}
    audit={k:member_coverage(v,profile,members[k]) for k,v in contributors.items()}
    if not amounts:
        return {'status':'missing_measurement'}
    # Zero-only coordinates have no logarithmic response; they are never imputed.
    full = observed_sum(list(amounts.values()),axis=0)
    full_coverage=member_coverage(list(amounts.values()),profile,list(amounts))
    amounts = {k:v for k,v in amounts.items() if quantity_coverage(v,profile)[0]}
    if not amounts or np.any(full <= 0):
        return {'status':'nonpositive_pool'}
    return {'status':'eligible','amounts':amounts,'full':full,'nq':profile['nq'],
            'members':dict(members),'full_count':len(members),'member_coverage':audit,'denominator_coverage':full_coverage,
            'observation_context':{k:profile[k] for k in ['nq','nc','qn','cn','paired','batch_q','batch_c','_missing_value_policy'] if k in profile}}


def compare(left, right, config):
    keys = sorted(set(left.get('amounts',{})) & set(right.get('amounts',{})))
    reason = left['status'] if left['status'] != 'eligible' else right['status']
    if reason == 'eligible' and len(keys) < minimum(config):
        reason = 'insufficient_features'
    out = {'shared_features':len(keys),'minimum_features':minimum(config),
           'modes':{mode:{'score':None,'status':reason} for mode in MODES},
           'features':[],'amounts':{},'composition':[]}
    if reason != 'eligible':
        return out
    from deployment.composition_modes import weighted_cosine
    values = []
    for view in (left,right):
        x = np.column_stack([view['amounts'][key] for key in keys])
        nq = view['nq']
        z = np.log2(x)
        context=view.get('observation_context') or dict(nq=nq,nc=len(x)-nq,paired=False)
        response = {'abundance':estimate(z,context)[0]}
        percent = {}
        for mode,pool in [('study',view['full']),('matched',observed_sum(x,axis=1))]:
            shares = 100*x/pool[:,None]
            logshare = z-np.log2(pool[:,None])
            context=view.get('observation_context') or dict(nq=nq,nc=len(x)-nq,paired=False)
            response[mode] = estimate(logshare,context)[0]
            percent[mode] = (np.nanmean(shares[nq:],axis=0), np.nanmean(shares[:nq],axis=0))
        amounts = (np.exp2(np.nanmean(z[nq:],axis=0)),np.exp2(np.nanmean(z[:nq],axis=0)))
        values.append((response,percent,amounts))
    fid = 'A1' if '-class-' in config else 'F1'
    for mode in MODES:
        score,status = weighted_cosine(values[0][0][mode],values[1][0][mode],keys,fid)
        out['modes'][mode] = {'score':score,'status':status}
    for i,key in enumerate(keys):
        out['features'].append([key,float(values[0][0]['abundance'][i]),float(values[1][0]['abundance'][i])])
        out['amounts'][key] = [float(v) for source in values for v in
                              (source[2][0][i],source[2][1][i],source[1]['matched'][0][i],source[1]['matched'][1][i])]
        out['composition'].append([key,*[float(source[0][mode][i]) for mode in ('study','matched') for source in values],
                                   *[float(source[1][mode][g][i]) for mode in ('study','matched') for source in values for g in (0,1)]])
    out['original_pool_features'] = [left['full_count'],right['full_count']]
    out['members'] = [{key:view['members'][key] for key in keys} for view in (left,right)]
    return out


def attach_grouped_result(result, query, model, options):
    """Use exactly the same grouped engine for an uploaded query in Python/R/Web/CLI."""
    import pandas as pd
    from cb_common import FullAdapter
    config=options['chain_config']
    if config not in CONFIGS:
        raise ValueError('Unknown Chain composition setting')
    mode=options.get('similarity_mode','abundance')
    if mode not in MODES:
        raise ValueError('Unknown similarity mode')
    by_id={r['id']:r for r in model.records}
    refs=[by_id[key] for key in result['tables']['profiles'].reference_id]
    adapter=FullAdapter([query,*(r['profile'] for r in refs)])
    views=[build_view(p,native,config) for p,native in zip(adapter.objects,adapter.natives)]
    scores,features=[],[]
    fid='A1' if '-class-' in config else 'F1'
    for j,record in enumerate(refs,1):
        detail=compare(views[0],views[j],config)
        selected=detail['modes'][mode]
        scores.append(dict(reference_id=record['id'],target=record['target'],source=record['source'],
                           shared_features=detail['shared_features'],minimum_features=detail['minimum_features'],**selected))
        if selected['score'] is not None:
            paired=detail['features'] if mode=='abundance' else [[row[0],row[1 if mode=='study' else 3],row[2 if mode=='study' else 4]] for row in detail['composition']]
            features.extend(dict(reference_id=record['id'],fingerprint=fid,feature=key,query_response=q,
                                 reference_response_or_kernel_projection=r) for key,q,r in paired)
    table=pd.DataFrame(scores).assign(similarity_mode=mode,chain_config=config)
    source=table.dropna(subset=['score']).groupby(['target','source']).agg(score=('score','mean'),shared_features=('shared_features','mean'),eligible_references=('score','size'))
    ranked=source.groupby(level=0).agg(score=('score','mean'),shared_features=('shared_features','mean'),eligible_references=('eligible_references','sum'),eligible_sources=('score','size'))
    ranked=ranked.reindex(sorted({r['target'] for r in refs})).rename_axis('target').reset_index()
    ranked['fingerprint']=fid
    ranked['similarity_mode']=mode
    ranked['chain_config']=config
    ranked['rank_positive']=ranked.score.rank(method='average',ascending=False)
    ranked['rank_inverse']=ranked.score.where(ranked.score<0).rank(method='average')
    for column in ('eligible_references','eligible_sources'):
        ranked[column]=ranked[column].fillna(0).astype(int)
    result['tables']['composition_profile_scores']=table
    result['tables']['composition_source_scores']=source.reset_index().assign(similarity_mode=mode,chain_config=config)
    result['tables']['selected_fingerprint_ranking']=ranked.sort_values(['rank_positive','target'],na_position='last')
    result['tables']['selected_fingerprint_feature_contributions']=pd.DataFrame(features,columns=['reference_id','fingerprint','feature','query_response','reference_response_or_kernel_projection'])
    result['tables']['selected_fingerprint_validation']=pd.DataFrame([dict(fingerprint=fid,chain_config=config,similarity_mode=mode,validation_status='not_benchmarked')])
    result['audit'].update(chain_config=config,similarity_mode=mode,chain_composition_version=VERSION,
        fingerprint_validation_scope='Optional grouped chain comparison; not the frozen manuscript benchmark',
        minimum_shared_features=minimum(config),score_is_target_probability=False,
        percentage_denominator='all supported selected-level coordinates (full) or matched pair coordinates (shared)',
        selected_mode_finite_candidates=int(ranked.score.notna().sum()))
    return result

"""Transparent measurement/influence receipts; never alter a retrieval score."""
import hashlib
import numpy as np
import pandas as pd

def attach_framework_support(result):
    # Identity/policy helpers may receive audit-only records or historical
    # transport fixtures. Optional diagnostics must not change that contract.
    if 'tables' not in result:
        return result
    if 'profile_scoring_support' in result['tables']:
        return result
    t=result['tables'];p=t.get('profiles',pd.DataFrame());f=t.get('paired_features',pd.DataFrame())
    required_p={'reference_id','reference_target','source','species_similarity'}
    required_f={'reference_id','reference_target','source','lipid','query_log2FC','reference_log2FC','cosine_contribution'}
    if (len(p) and not required_p.issubset(p)) or (len(f) and not required_f.issubset(f)):
        result['audit']['framework_support']=dict(status='unavailable_for_this_result_schema',score_changed=False)
        return result
    support=[];classes=[]
    weights={}
    if len(p):
        eligible=p[np.isfinite(p.species_similarity)]
        n=eligible.groupby(['reference_target','source']).size()
        sources=eligible.groupby('reference_target').source.nunique()
        for r in eligible.itertuples():
            weights[r.reference_id]=1/float(n.loc[(r.reference_target,r.source)]*sources.loc[r.reference_target])
    for pid,g in f.groupby('reference_id') if len(f) else []:
        a=g.query_log2FC.to_numpy(float);b=g.reference_log2FC.to_numpy(float)
        aa=float(a@a);bb=float(b@b);ab=float(a@b);den=np.sqrt(aa*bb)
        product=a*b;contrib=product/den if den>0 else np.full(len(a),np.nan)
        raw=ab/den if den>0 else np.nan
        dd=np.sqrt(np.maximum(aa-a*a,0)*np.maximum(bb-b*b,0))
        loo=np.divide(ab-product,dd,out=np.full(len(a),np.nan),where=dd>1e-14)
        total=float(np.nansum(np.abs(contrib))) if den>0 else np.nan
        largest=float(np.nanmax(np.abs(contrib))) if den>0 else np.nan
        group=g.copy();group['lipid_class']=group.lipid.map(lambda x:str(x).split(' ')[0])
        for cls,cg in group.groupby('lipid_class'):
            x=cg.query_log2FC.to_numpy(float);y=cg.reference_log2FC.to_numpy(float)
            d=np.sqrt(max(aa-float(x@x),0)*max(bb-float(y@y),0))
            value=(ab-float(x@y))/d if d>1e-14 else np.nan
            classes.append(dict(reference_id=pid,reference_target=g.reference_target.iloc[0],source=g.source.iloc[0],
                lipid_class=cls,shared_in_class=len(cg),remaining_shared=len(g)-len(cg),
                leave_class_out_raw_cosine=value,leave_class_out_eligible_at15=len(g)-len(cg)>=15,
                original_cosine=raw,score_recomputed_for_ranking=False))
        keys=sorted(g.lipid.astype(str));row=p[p.reference_id.eq(pid)].iloc[0]
        support.append(dict(reference_id=pid,reference_target=g.reference_target.iloc[0],source=g.source.iloc[0],
            shared_lipids=len(g),shared_classes=';'.join(sorted(set(group.lipid_class))),class_count=group.lipid_class.nunique(),
            panel_sha256=hashlib.sha256('\n'.join(keys).encode()).hexdigest(),
            query_coverage=getattr(row,'query_coverage',np.nan),reference_coverage=getattr(row,'reference_coverage',np.nan),
            species_score_eligible=bool(np.isfinite(row.species_similarity)),raw_cosine=raw,
            maximum_absolute_contribution_fraction=largest/total if total>0 else np.nan,
            effective_absolute_contributors=total*total/float(np.nansum(contrib**2)) if total>0 else np.nan,
            maximum_signed_net_fraction=float(contrib[np.nanargmax(np.abs(contrib))]/raw) if den>0 and abs(raw)>1e-14 else np.nan,
            leave_one_lipid_min_raw_cosine=float(np.nanmin(loo)) if np.isfinite(loo).any() else np.nan,
            leave_one_lipid_max_raw_cosine=float(np.nanmax(loo)) if np.isfinite(loo).any() else np.nan,
            leave_one_lipid_remaining_shared=len(g)-1,leave_one_lipid_eligible_at15=len(g)-1>=15,
            original_species_source_balance_weight=weights.get(pid,np.nan),
            support_interpretation='Descriptive measured-feature support; correlated lipids are not independent observations; no probability calibration'))
    s=pd.DataFrame(support);t['profile_scoring_support']=s;t['leave_one_class_out']=pd.DataFrame(classes)
    if len(f):
        f=f.copy();f['original_species_source_balance_weight']=f.reference_id.map(weights)
        f['original_species_gene_score_contribution']=f.cosine_contribution*f.original_species_source_balance_weight
        t['paired_features']=f
    source=[]
    if len(p):
        z=p[np.isfinite(p.species_similarity)]
        for (target,src),g in z.groupby(['reference_target','source']):
            ns=z[z.reference_target.eq(target)].source.nunique();value=g.species_similarity.mean()
            source.append(dict(reference_target=target,source=src,eligible_profiles=len(g),
                source_mean_original_species=value,independent_reference_source_count=ns,
                source_weight=1/ns,gene_score_contribution=value/ns,
                minimum_profile_species_score=g.species_similarity.min(),maximum_profile_species_score=g.species_similarity.max(),
                score_scope='original Species route only; other estimands are separate rankings'))
    t['source_score_contributions']=pd.DataFrame(source)
    strata=[]
    if len(s):
        for panel,g in s[s.species_score_eligible].groupby('panel_sha256'):
            agg=g.groupby(['reference_target','source']).raw_cosine.mean().groupby('reference_target').mean()
            rank=agg.rank(ascending=False,method='average')
            for target,value in agg.items():
                strata.append(dict(panel_sha256=panel,reference_target=target,panel_candidate_genes=len(agg),
                    within_panel_rank=rank[target],raw_species_score=value,shared_lipids=int(g.shared_lipids.iloc[0]),
                    interpretation='Exact coordinate stratum; quantitative compatibility remains separate. Do not merge ranks across panels.'))
    t['exact_panel_stratified_results']=pd.DataFrame(strata)
    result['audit']['framework_support']=dict(shared_species_minimum=15,score_changed=False,
        source_balanced_mean=True,contribution_weight_scope='original Species only',
        panel_null_calibration=False,rank_probability=False,
        note='Inspect panel, quantification, source agreement and influence together. Low concentration or high shared count is not calibrated target confidence.')
    return result

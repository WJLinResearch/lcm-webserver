"""Observed linear signal; NA is retained and never becomes an observed zero."""
import numpy as np
VERSION='LCM-observed-sum-1'

def observed_sum(values,axis=0):
    x=np.asarray(values,float)
    good=np.isfinite(x)
    total=np.sum(np.where(good,x,0.),axis=axis)
    return np.where(np.any(good,axis=axis),total,np.nan)

def member_coverage(values,context=None,members=None,axis=0):
    """Member-count coverage, never a claim about recovered analyte mass."""
    x=np.asarray(values,float)
    if x.ndim!=2:raise ValueError('Coverage requires fixed members by samples matrix')
    if axis!=0:x=np.moveaxis(x,axis,0)
    good=np.isfinite(x);n=x.shape[0];counts=good.sum(0);fraction=counts/n if n else np.full(x.shape[1],np.nan)
    out=dict(contract=VERSION,expected_members=n,observed_members=counts.tolist(),
             observed_member_fraction=fraction.tolist(),all_missing_samples=np.flatnonzero(counts==0).tolist(),
             variable_membership=bool(good.shape[1] and not np.all(good==good[:,[0]])),
             interpretation='Observed member count; not mass coverage or an imputed complete total')
    if members is not None:
        if len(members)!=n:raise ValueError('Member identifiers must match fixed universe')
        out['members']=list(members)
    if context and isinstance(context.get('nq'),int):
        nq=context['nq'];q=fraction[:nq];c=fraction[nq:]
        out.update(treatment_mean_fraction=float(np.mean(q)),control_mean_fraction=float(np.mean(c)),
                   group_mean_fraction_difference=float(np.mean(q)-np.mean(c)),
                   group_membership_unequal=bool(np.any(good[:,:nq].mean(1)!=good[:,nq:].mean(1))),
                   sample_ids=list(context.get('qn',[]))+list(context.get('cn',[])))
    return out

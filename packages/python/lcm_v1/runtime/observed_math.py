"""Observed-value estimands for the fixed, groupwise 60% policy."""
import math,warnings
import numpy as np

VERSION='observed60-1'
FRACTION=.6

def required(n):return max(1,math.ceil(FRACTION*n-1e-12))

def coverage(z,o):
    z=np.asarray(z,float)
    if z.ndim==1:z=z[:,None]
    nq=int(o['nq']);q=z[:nq];c=z[nq:]
    if not len(q) or not len(c):return np.zeros(z.shape[1],bool)
    if o.get('paired'):
        if q.shape!=c.shape:raise ValueError('Paired observations must align')
        return (np.isfinite(q)&np.isfinite(c)).sum(0)>=required(len(q))
    if 'batch_q' in o:
        result=np.ones(z.shape[1],bool)
        for batch in sorted(set(o['batch_q'])):
            qb=q[np.asarray(o['batch_q'])==batch];cb=c[np.asarray(o['batch_c'])==batch]
            if not len(qb) or not len(cb):return np.zeros(z.shape[1],bool)
            result&=(np.isfinite(qb).sum(0)>=required(len(qb)))&(np.isfinite(cb).sum(0)>=required(len(cb)))
        return result
    return (np.isfinite(q).sum(0)>=required(len(q)))&(np.isfinite(c).sum(0)>=required(len(c)))

def quantity_coverage(values,o,logged=False):
    x=np.asarray(values,float)
    if x.ndim==1:x=x[:,None]
    valid=np.isfinite(x)&(True if logged else x>0)
    return coverage(np.where(valid,x,np.nan),o)

def estimate(z,o):
    z=np.asarray(z,float)
    if z.ndim==1:z=z[:,None]
    nq=int(o['nq']);q=z[:nq];c=z[nq:]
    if not o.get('_missing_value_policy') and not np.isfinite(z).all():
        # Frozen records do not silently acquire a new missingness definition.
        return np.full(z.shape[1],np.nan),np.full(z.shape[1],np.nan)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        if 'batch_q' in o:
            vals=[]
            for batch in sorted(set(o['batch_q'])):
                qb=q[np.asarray(o['batch_q'])==batch];cb=c[np.asarray(o['batch_c'])==batch]
                vals.append(np.nanmean(qb,0)-np.nanmean(cb,0))
            v=np.asarray(vals);e=v.mean(0);se=v.std(0,ddof=1)/np.sqrt(len(v))
        elif o.get('paired'):
            if q.shape!=c.shape or o['qn']!=o['cn']:raise ValueError('Paired observations must have matched biological IDs')
            d=q-c;n=np.isfinite(d).sum(0)
            e=np.nanmean(d,0);se=np.nanstd(d,0,ddof=1)/np.sqrt(n)
        else:
            nqv=np.isfinite(q).sum(0);ncv=np.isfinite(c).sum(0)
            e=np.nanmean(q,0)-np.nanmean(c,0)
            se=np.sqrt(np.nanvar(q,0,ddof=1)/nqv+np.nanvar(c,0,ddof=1)/ncv)
    valid=coverage(z,o) if o.get('_missing_value_policy') else np.isfinite(z).all(0)
    return np.where(valid,e,np.nan),np.where(valid,se,np.nan)

def filter_vector(v):
    if not v:return v
    mask=np.isfinite(np.asarray(v['e'],float))
    if not mask.any():return None
    out=dict(v);out['keys']=[k for k,ok in zip(v['keys'],mask) if ok]
    for k in ['e','se']:
        if v.get(k) is not None:out[k]=np.asarray(v[k])[mask]
    if v.get('z') is not None:out['z']=np.asarray(v['z'])[:,mask]
    return out

def strength(o,v,seed):
    empty=(np.nan,np.nan,np.nan,'insufficient sample-level controls')
    if not v or v.get('z') is None or o.get('summary_only') or not isinstance(o.get('nq'),int) or min(o['nq'],o['nc'])<2:return empty
    rms=float(np.sqrt(np.mean(np.asarray(v['e'])**2)))
    if o.get('paired'):return rms,np.nan,np.nan,'paired sham unavailable'
    z=np.asarray(v['z']);cc=z[o['nq']:];rng=np.random.default_rng(20261203+seed);null=[]
    minn=int(v.get('_minimum_features',1))
    for _ in range(256):
        if 'batch_q' in o:
            ds=[]
            for batch in sorted(set(o['batch_q'])):
                c=cc[np.asarray(o['batch_c'])==batch];nq=sum(x==batch for x in o['batch_q'])
                sampled=np.concatenate([c[rng.integers(len(c),size=nq)],c[rng.integers(len(c),size=len(c))]])
                boot=dict(o,nq=nq,nc=len(c));boot.pop('batch_q',None);boot.pop('batch_c',None)
                ds.append(estimate(sampled,boot)[0])
            ef=np.asarray(ds).mean(0)
        else:
            sampled=np.concatenate([cc[rng.integers(len(cc),size=o['nq'])],cc[rng.integers(len(cc),size=len(cc))]])
            boot=dict(o,nc=len(cc));ef=estimate(sampled,boot)[0]
        valid=np.isfinite(ef)
        null.append(float(np.sqrt(np.mean(ef[valid]**2))) if valid.sum()>=minn else np.nan)
    # Preserve the registered 256-draw procedure. Inadequate draws do not get
    # replaced, imputed or silently removed to obtain a favorable threshold.
    if not np.isfinite(null).all():return rms,np.nan,np.nan,'256 control-vector draws; at least one draw lacked the required observed features'
    return rms,float(np.quantile(null,.9)),float(np.quantile(null,.95)),'256 whole-control-vector bootstrap; observed60 estimand; dependent diagnostic'

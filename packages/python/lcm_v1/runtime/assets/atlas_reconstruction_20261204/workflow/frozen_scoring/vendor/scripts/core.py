from pathlib import Path
import json, re
import numpy as np
import pandas as pd
from scipy.stats import rankdata

ROOT=Path(__file__).resolve().parents[1]
CFG=json.loads((ROOT/'config/benchmark.json').read_text())
CLASSES={'PC','PE','PS','PI','PG','PA','LPC','LPE','LPS','LPI','LPG','LPA','DG','TG','CE','Cer','SM','HexCer','Hex2Cer'}

def canonical(name):
    if name in ['Chol','Cholesterol']: return 'Cholesterol'
    if not isinstance(name,str) or ' ' not in name:return None
    cls,rest=name.split(' ',1); cls={'DAG':'DG','TAG':'TG'}.get(cls,cls)
    if cls not in CLASSES:return None
    prefix=rest[:2] if rest.startswith(('O-','P-')) else ''
    rest=rest[len(prefix):]
    if not re.fullmatch(r'\d+:\d+(?:;O?\d+)?(?:[_/]\d+:\d+(?:;O?\d+)?)*',rest):return None
    chains=[re.fullmatch(r'(\d+):(\d+)(?:;O?(\d+))?',p).groups() for p in re.split('[_/]',rest)]
    carbon=sum(int(p[0]) for p in chains); db=sum(int(p[1]) for p in chains)
    oxygen=sum(int(p[2] or 0) for p in chains)
    return f'{cls} {prefix}{carbon}:{db}'+(f';O{oxygen}' if oxygen else '')

def properties(key):
    m=re.fullmatch(r'(\w+) (O-|P-)?(\d+):(\d+)(?:;O(\d+))?',key)
    if not m:return {'class':key,'linkage':'','carbon':np.nan,'db':np.nan,'oxygen':np.nan}
    cls,link,c,d,o=m.groups()
    return {'class':cls,'linkage':link or '', 'carbon':int(c),'db':int(d),'oxygen':int(o or 0)}

def cosine(a,b):
    a=np.asarray(a,float);b=np.asarray(b,float)
    den=np.linalg.norm(a)*np.linalg.norm(b)
    return float(a@b/den) if den>1e-14 else np.nan

def paired_views(keys):
    if not keys:return [],[]
    prop=pd.DataFrame([properties(k) for k in keys])
    class_groups=[]; regression_groups=[]
    # Ether linkage and oxygen strata are retained for remodeling regressions.
    for cls,ix in prop.groupby('class',sort=True).groups.items():
        ix=np.asarray(list(ix),int)
        if len(ix)>=CFG['minimum_lipids_per_class']:class_groups.append((cls,ix))
    for group,ix in prop.groupby(['class','linkage','oxygen'],dropna=True,sort=True).groups.items():
        ix=np.asarray(list(ix),int)
        if len(ix)<CFG['minimum_lipids_regression']:continue
        x=prop.loc[ix,['carbon','db']].to_numpy(float)
        sd=x.std(axis=0)
        if not np.isfinite(x).all() or np.any(sd<1e-12):continue
        x=(x-x.mean(axis=0))/sd
        design=np.column_stack([np.ones(len(ix)),x])
        if np.linalg.matrix_rank(design)<3 or np.linalg.cond(design)>CFG['maximum_design_condition_number']:continue
        regression_groups.append((str(group),ix,np.linalg.pinv(design)))
    return class_groups,regression_groups

def score_all(a, refs, keys):
    """All methods see exactly the same paired panel; columns are candidates."""
    a=np.asarray(a,float);refs=np.asarray(refs,float)
    n=len(keys); m=refs.shape[1]
    result={f'M{i}':np.full(m,np.nan) for i in range(5)}
    cg,rg=paired_views(keys)
    details={'n_shared':n,'n_classes_M2':len(cg),'n_strata_M3':len(rg)}
    if n<CFG['minimum_shared_lipids']:return result,details
    if np.std(a)>1e-14:
        ar=rankdata(a);ar-=ar.mean()
        br=np.apply_along_axis(rankdata,0,refs);br-=br.mean(axis=0)
        denom=np.linalg.norm(ar)*np.linalg.norm(br,axis=0)
        result['M0']=np.divide(ar@br,denom,out=np.full(m,np.nan),where=denom>1e-14)
    denom=np.linalg.norm(a)*np.linalg.norm(refs,axis=0)
    result['M1']=np.divide(a@refs,denom,out=np.full(m,np.nan),where=denom>1e-14)
    if len(cg)>=CFG['minimum_classes_M2']:
        qa=np.array([np.median(a[ix]) for _,ix in cg]);rb=np.array([np.median(refs[ix],axis=0) for _,ix in cg])
        denom=np.linalg.norm(qa)*np.linalg.norm(rb,axis=0)
        result['M2']=np.divide(qa@rb,denom,out=np.full(m,np.nan),where=denom>1e-14)
    if len(rg)>=CFG['minimum_classes_M3']:
        qa=np.concatenate([(pinv@a[ix])[1:] for _,ix,pinv in rg]);rb=np.concatenate([(pinv@refs[ix])[1:] for _,ix,pinv in rg],axis=0)
        denom=np.linalg.norm(qa)*np.linalg.norm(rb,axis=0)
        result['M3']=np.divide(qa@rb,denom,out=np.full(m,np.nan),where=denom>1e-14)
    result['M4']=sum(CFG['M4_weights'][v]*result[v] for v in ['M1','M2','M3'])
    return result,details

def correct_rank(scores, targets, true):
    targets=np.asarray(targets);scores=np.asarray(scores,float)
    valid=np.isfinite(scores); positives=(targets==true)&valid
    if not positives.any():return np.nan
    value=np.max(scores[positives])
    # Average tied position is independent of candidate order; multiple positives use best score.
    return float(np.sum(scores[valid]>value)+(np.sum(scores[valid]==value)+1)/2)

def metric_row(scores,targets,true):
    targets=np.asarray(targets);scores=np.asarray(scores,float)
    pos=targets==true;valid=np.isfinite(scores)
    rank=correct_rank(scores,targets,true)
    neg=scores[~pos&valid]
    return {'rank':rank,'reciprocal_rank':1/rank if np.isfinite(rank) else 0.,
            'top1':int(rank<=1) if np.isfinite(rank) else 0,
            'top5':int(rank<=5) if np.isfinite(rank) else 0,
            'top10':int(rank<=10) if np.isfinite(rank) else 0,
            'abstained':not np.isfinite(rank), 'candidate_count':len(scores),
            'scored_candidates':int(valid.sum()),'eligible_positive_count':int(pos.sum()),
            'true_similarity':float(np.max(scores[pos&valid])) if (pos&valid).any() else np.nan,
            'best_non_target_similarity':float(np.max(neg)) if len(neg) else np.nan}

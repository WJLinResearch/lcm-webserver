"""Bidirectional weighted KS (WTCS), not top-feature cosine or L1000 Tau."""
from mlc_common import *
def weighted_es(order,values,signature):
    hit=np.array([k in signature for k in order]);nh=int(hit.sum());n=len(hit)
    if nh==0 or nh==n:return np.nan
    weight=np.abs(values)*hit;s=weight.sum()
    if s<=1e-14:return np.nan
    walk=np.cumsum(weight/s-(~hit)/(n-nh));hi=float(walk.max());lo=float(walk.min())
    return hi if abs(hi)>=abs(lo) else lo
def wtcs(q,r,size=10):
    if not q or not r:return np.nan,dict(status='missing_species',shared=0)
    qm=dict(zip(q['keys'],q['e']));rm=dict(zip(r['keys'],r['e']))
    up=sorted([k for k,v in qm.items() if v>0],key=lambda k:(-qm[k],k))[:size];down=sorted([k for k,v in qm.items() if v<0],key=lambda k:(qm[k],k))[:size]
    common=set(qm)&set(rm);u=set(up)&common;d=set(down)&common
    info=dict(shared=len(common),up_signature=len(up),down_signature=len(down),up_mapped=len(u),down_mapped=len(d),up_coverage=len(u)/max(1,len(up)),down_coverage=len(d)/max(1,len(down)),classes=len({k.split()[0] for k in common}))
    if len(common)<15 or min(len(u),len(d))<3 or min(info['up_coverage'],info['down_coverage'])<.5:return np.nan,dict(info,status='insufficient_signature_support')
    order=sorted(common,key=lambda k:(-rm[k],k));v=np.array([rm[k] for k in order]);eu=weighted_es(order,v,u);ed=weighted_es(order,v,d)
    if not np.isfinite(eu*ed):return np.nan,dict(info,status='undefined_ES')
    score=(eu-ed)/2 if eu*ed<0 else 0.
    return score,dict(info,status='eligible',ES_up=eu,ES_down=ed,reference_tied_fraction=1-len(set(v))/len(v))

def signed_background(scores,reg,support,classcounts):
    """Actual train-reference gene-balanced magnitudes; sign never comes from percentile."""
    out=np.full(len(scores),np.nan);nnull=np.zeros(len(scores),int)
    bins=np.digitize(support,[15,30,60]);cb=(np.asarray(classcounts)>=4).astype(int)
    for j,x in enumerate(scores):
        if not np.isfinite(x):continue
        row=reg.iloc[j];mask=(reg.source_family_id.eq(row.source_family_id)&reg.perturbation_type.eq(row.perturbation_type)&(bins==bins[j])&(cb==cb[j])&np.isfinite(scores))
        # Leave the candidate gene out of its own empirical background, no query label used.
        mask &= reg.exact_target_key.ne(row.exact_target_key)
        b=pd.DataFrame({'gene':reg.loc[mask,'exact_target_key'],'magnitude':np.abs(scores[mask])}).groupby('gene').magnitude.mean().to_numpy();nnull[j]=len(b)
        if len(b)>=5:out[j]=np.sign(x)*(np.sum(b<abs(x))+.5*np.sum(b==abs(x))+.5)/(len(b)+1)
    return out,nnull

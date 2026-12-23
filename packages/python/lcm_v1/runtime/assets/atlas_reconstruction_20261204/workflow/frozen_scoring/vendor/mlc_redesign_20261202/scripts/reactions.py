"""Fixed reaction-associated channels; no inferred positional isomers or flux."""
from mlc_common import *
from matched import PANEL_REGISTRY
REGISTRY=[
 dict(id='HG_PS_PE',numerator='PE',denominator='PS',resource='RHEA:41484;RHEA:41488;RHEA:41492',evidence='headgroup conversion; direction of ratio is PE/PS; cofactors and compartment not measured',enzymes='PTDSS2/PISD;multiple reactions;not uniquely assigned'),
 dict(id='HG_PS_PC',numerator='PS',denominator='PC',resource='RHEA:45088',evidence='serine base exchange;same supported acyl backbone;not flux',enzymes='PTDSS1'),
 dict(id='HG_SM_Cer',numerator='SM',denominator='Cer',resource='RHEA:16273;RHEA:45300',evidence='opposing synthesis/hydrolysis possible;preserve base+Nacyl where identified',enzymes='SGMS/SMPD;ambiguous'),
 dict(id='HG_HexCer_Cer',numerator='HexCer',denominator='Cer',resource='RHEA:34611;RHEA:34755',evidence='glycosylation/hydrolysis balance;HexCer stereochemistry unresolved',enzymes='UGCG/GBA;ambiguous'),
 dict(id='ELONG_sat_C16_C18',numerator='18:0',denominator='16:0',resource='10.1038/s41467-025-56894-8',evidence='bound-acyl remodeling proxy;actual elongase substrate is acyl-CoA',enzymes='ELOVL6-associated;not unique'),
 dict(id='ELONG_PUFA',numerator='20:2;20:3;20:4;20:5;22:4;22:5;22:6',denominator='18:2;18:3;18:4;18:5;20:4;20:5;20:6',resource='10.1194/jlr.M800383-JLR200',evidence='supported +2C PUFA balances;omega position unknown;not uniquely ELOVL5',enzymes='ELOVL2/ELOVL5-associated;ambiguous'),
 dict(id='DESAT_C16_C18',numerator='16:1;18:1',denominator='16:0;18:0',resource='10.1038/s41467-022-30374-9',evidence='bound-acyl saturation balance;double-bond position and acyl-CoA not measured',enzymes='SCD-associated;not uniquely assigned'),
 dict(id='Cer_Nacyl',numerator='Cer N-acyl centered distribution',denominator='same carrier geometric mean',resource='10.1038/s41467-023-42595-7;10.1016/j.jlr.2025.100832',evidence='chain-role resolved;CERS preferences overlap;not substrate/product activity',enzymes='CERS1-6;competitive interpretation only')]

def reaction_vectors(a):
    out={};s=a.get('S3')
    if s:
        for cfg in REGISTRY[:4]:
            vals={}
            for k,v in zip(s['keys'],s['e']):
                x,y=k.split(' ~ ');ca,cb=x.split()[0],y.split()[0]
                if (ca,cb)==(cfg['numerator'],cfg['denominator']):vals[k]=v
                elif (cb,ca)==(cfg['numerator'],cfg['denominator']):vals[y+' ~ '+x]=-v
            if vals:out[cfg['id']]=vals
    for fid,rid,test in [('A2','ELONG_sat_C16_C18',lambda x:x=='18:0/16:0'),('A2','ELONG_PUFA',lambda x:x in ['20:2/18:2','20:3/18:3','20:4/18:4','20:5/18:5','22:4/20:4','22:5/20:5','22:6/20:6']),('A3','DESAT_C16_C18',lambda x:x in ['16:1/16:0','18:1/18:0']),('A4','Cer_Nacyl',lambda x:True)]:
        v=a.get(fid)
        if v:
            d={k:e for k,e in zip(v['keys'],v['e']) if test(k.split('|')[-1]) and (rid!='Cer_Nacyl' or k.startswith('Cer|'))}
            if d:out[rid]=d
    return out

def score_reactions(adapter,i,j):
    qp,rp,qm,rm,aq,ar,info=adapter.inputs(i,j)
    # S3 uses supported same-parent reaction contrasts. Acyl channels use strict matched molecules/roles.
    q=reaction_vectors({**qp,**{k:v for k,v in aq.items() if k.startswith('A')}});r=reaction_vectors({**rp,**{k:v for k,v in ar.items() if k.startswith('A')}})
    rows=[];vals=[]
    for cfg in REGISTRY:
        rid=cfg['id'];x=q.get(rid,{});y=r.get(rid,{});keys=sorted(set(x)&set(y));n=len(keys)
        # Fixed three balances/roles minimum for a low-dimensional reaction channel; no outcome tuning.
        val=safe_cos(np.array([x[k] for k in keys]),np.array([y[k] for k in keys])) if n>=3 else np.nan
        vals.append(val);rows.append(dict(module=rid,score=val,shared_features=n,features=';'.join(keys),status='eligible' if np.isfinite(val) else 'insufficient_or_zero_response'))
    return ev.safe_mean(np.array(vals)),rows

def write_registry():
    pd.DataFrame(REGISTRY).to_csv(R/'reaction_annotation_registry.csv',index=False)
    d=pd.read_csv(D/'linex/linex2/data/Rhea_reactions_for_curation.csv');ids={z for r in REGISTRY for z in r['resource'].split(';') if z.startswith('RHEA:')}
    d[d.reaction_IDs.apply(lambda x:bool(set(str(x).split(';'))&ids))].to_csv(R/'linex_curated_reaction_evidence.csv',index=False)

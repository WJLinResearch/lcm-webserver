"""Isolated adapters; historical profiles and fingerprint definitions are immutable."""
from pathlib import Path
import os,sys,json,pickle,hashlib,datetime,copy,re
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1]; PROJECT=ROOT.parent
D=ROOT/'data'; R=ROOT/'results'; C=ROOT/'config'
sys.path.insert(0,str(PROJECT/'connectivity_map_20261201/scripts'))
import lcm,evaluate as ev
from profiles import contrast,estimate
from features import vector,CFG as FCFG
PROTOCOL=json.loads((C/'module_protocol.json').read_text())
IDS=lcm.IDS
def freeze(name,paths,status):
    pins={str(p.relative_to(PROJECT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}
    f=C/name
    if f.exists():assert json.loads(f.read_text())['files']==pins,'Frozen method changed: '+name
    else:f.write_text(json.dumps(dict(files=pins,status=status,utc=datetime.datetime.now(datetime.timezone.utc).isoformat()),indent=2))
def base_objects():return pickle.loads((PROJECT/'panel_calibration_20261202/data/all_acquired_profiles_v2.pkl').read_bytes())
def base_registry():return pd.read_csv(PROJECT/'panel_calibration_20261202/results/reference_registry_all_acquired_v2.csv',dtype={'taxid':str},keep_default_na=False)
def ortho():
    d=pd.read_csv(PROJECT/'panel_calibration_20261202/results/verified_orthology_pairs.csv'); mp={}
    for r in d.itertuples():mp[r.mouse_key]=r.group;mp[r.human_key]=r.group
    return mp
def symbol_for_module(key):
    if key.startswith('10090|'):
        d=pd.read_csv(PROJECT/'panel_calibration_20261202/results/verified_orthology_pairs.csv'); a=d[d.mouse_key.eq(key)]
        if len(a)==1:return a.iloc[0].human_key.split('|')[1]
    return key.split('|')[-1]
def native(o):
    # Class-only and partially resolved N-acyl measurements never become S1/S2.
    out=lcm.native(o) if o.get('parents') or o.get('summary') else {}
    def put(fid,vals):
        if vals:
            keys=sorted(vals);z=np.column_stack([vals[k] for k in keys]);e,se=estimate(z,o)
            out[fid]=dict(keys=tuple(keys),e=e,n_measurements=len(o.get('measurement_quantities',{})))
    if o.get('class_quantities'):
        cq=o['class_quantities'];put('C1',{c:np.log2(v) for c,v in cq.items()})
        put('C2',{p+'/'+s:np.log2(cq[p]/cq[s]) for p,s in FCFG['class_ratios'] if p in cq and s in cq})
        if o.get('class_pool_compatible',True):
            total=np.sum(list(cq.values()),axis=0);put('C3',{c:np.log2(v/total) for c,v in cq.items()})
    if o.get('partial_acyl_quantities'):
        # Reuse original A1–A6 definitions, combining all supported chains of each carrier.
        # No invented sphingoid base; no synthetic molecular names or exact species.
        car={}
        for k,v in o.get('mols',{}).items():
            for chain in o['mol_meta'][k]['acyl']:
                a=(o['mol_meta'][k]['cls'],tuple(chain));car[a]=car.get(a,0)+v
        for (cls,chain),v in o['partial_acyl_quantities'].items():car[(cls,chain)]=car.get((cls,chain),0)+v
        label=lambda a:f'{a[0]}:{a[1]}'
        put('A1',{c+'|'+label(a):np.log2(v) for (c,a),v in car.items()})
        for fid,dc,dd in [('A2',2,0),('A3',0,1)]:
            put(fid,{c+'|'+label((a[0]+dc,a[1]+dd))+'/'+label(a):np.log2(car[(c,(a[0]+dc,a[1]+dd))]/v) for (c,a),v in car.items() if (c,(a[0]+dc,a[1]+dd)) in car})
        a4={};a5={};a6={}
        for c in sorted({c for c,a in car}):
            pool={a:v for (cc,a),v in car.items() if cc==c};total=np.sum(list(pool.values()),axis=0)
            if len(pool)>=2:
                lm=np.mean([np.log2(v) for v in pool.values()],axis=0);a4.update({c+'|'+label(a):np.log2(v)-lm for a,v in pool.items()})
            for dest,grp in [(a5,lambda a:'C'+str(a[0])),(a6,lambda a:'SFA' if a[1]==0 else 'MUFA' if a[1]==1 else 'PUFA')]:
                agg={}
                for a,v in pool.items():g=grp(a);agg[g]=agg.get(g,0)+v
                dest.update({c+'|'+g:np.log2(v/total) for g,v in agg.items()})
        put('A4',a4);put('A5',a5);put('A6',a6)
    return out
def restrict_vector(v,classes):
    if not v or not classes:return v
    keys=v['keys'];ok=[i for i,k in enumerate(keys) if k.split('|')[0].split(' ')[0] in classes]
    return dict(keys=tuple(keys[i] for i in ok),e=v['e'][ok],n_measurements=v['n_measurements']) if ok else None
def compare(a,b,fid):
    if fid=='T2':return lcm.landscape(a.get('S1'),b.get('S1'))
    if fid in ['T3','T4']:return lcm.kernel_score(a.get(fid),b.get(fid),fid)
    return lcm.dot_score(a.get(fid),b.get(fid),fid)
def row_for(o,index):
    return dict(profile_index=index,profile_id=o['id'],source_family_id=o['source'],target_symbol=o['target'],exact_target_key=o['taxid']+'|'+o['target'],taxid=o['taxid'],organism='Mus musculus' if o['taxid']=='10090' else 'Homo sapiens',perturbation_type=o['ptype'],primary_genetic_query=o['ptype'] in ['KD','KO','ASO'],eligible=True,role=o['role'],context=o['context'],DOI=o['DOI'],source_URL=o['source_URL'],n_treated=o['nq'],n_control=o['nc'],sample_level=True,sum_lipids=len(o['parents']),molecular_lipids=len(o['mols']),partial_Nacyl_measurements=len(o.get('partial_acyl_quantities',{})),quantification=o['quantification'],unit=o['unit'],redistribution=o['redistribution'],shared_control_ids=';'.join(map(str,o['cn'])),annotation_level=o['annotation_level'])

import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
from pathlib import Path
import sys,re,json,hashlib,datetime,itertools
from collections import Counter
import numpy as np,pandas as pd
from scipy.stats import rankdata
from sklearn.metrics import roc_auc_score
ROOT=Path(__file__).resolve().parents[1];PROJECT=ROOT.parents[1];R=ROOT/'results';D=ROOT/'data'
sys.path.insert(0,str(PROJECT/'scripts'))
from core import canonical,properties,cosine,metric_row
CFG=json.loads((ROOT/'config/protocol.json').read_text());RULES=json.loads((ROOT.parent/'config/protocol.json').read_text())['rules']
MODELS=CFG['models'];GLYC={'PC':2,'PE':2,'PS':2,'PI':2,'PG':2,'PA':2,'DG':2,'TG':3,'LPC':1,'LPE':1,'LPS':1,'LPI':1,'LPG':1,'LPA':1,'CE':1}

def annotate(name):
    n=re.sub(r'\+(?:H|NH4|Na|HCOO|CH3COO)$','',str(name).strip()).replace('Hex1Cer','HexCer')
    m=re.fullmatch(r'(\w+)\(([^()]+)\)(?:[ab])?',n)
    if m:n=m[1]+' '+m[2]
    cls,sep,tail=n.partition(' ');cls={'DAG':'DG','TAG':'TG'}.get(cls,cls)
    if not sep:return None
    parts=re.split('[_/]',tail);chains=[];base=None
    # Explicit sphingoid base is structurally distinct from an esterified/N-acyl chain.
    if cls in ['Cer','SM','HexCer','Hex2Cer']:
        bm=re.fullmatch(r'([dmt])?(\d+):(\d+)(?:;O?(\d+))?',parts[0])
        if bm and len(parts)==2:
            hyd,c,db,o=bm.groups();ox=int(o or {'d':2,'m':1,'t':3}.get(hyd,0))
            am=re.fullmatch(r'(\d+):(\d+)(?:;O?0)?',parts[1])
            if am and ox:
                ac=(int(am[1]),int(am[2]));base=(int(c),int(db),ox);chains=[ac];key=f'{cls} {base[0]+ac[0]}:{base[1]+ac[1]};O{ox}';mol=f'{cls}|B{base[0]}:{base[1]};O{ox}|A{ac[0]}:{ac[1]}'
                return dict(cls=cls,key=key,mol=mol,acyl=chains,original=name,resolution='explicit sphingoid and N-acyl;positions unresolved')
    key=canonical(cls+' '+tail)
    if key is None:return None
    if cls in GLYC and len(parts)==GLYC[cls] and not tail.startswith(('O-','P-')):
        ms=[re.fullmatch(r'(\d+):(\d+)(?:;O?0)?',p) for p in parts]
        if all(ms):chains=[(int(m[1]),int(m[2])) for m in ms]
    mol=(cls+'|'+'_'.join(f'{c}:{db}' for c,db in sorted(chains))) if chains else None
    return dict(cls=cls,key=key,mol=mol,acyl=chains,original=name,resolution='explicitacyl' if chains else 'sum_or_ether;noFAinference')

def contrast(source,sid,target,names,q,c,qn,cn,context,paired=False):
    ann=[annotate(n) for n in names];valid=np.isfinite(np.r_[q,c]).all(axis=0)&(np.r_[q,c]>0).all(axis=0);groups={};mols={};mapping=[]
    for i,a in enumerate(ann):
        mapping.append(dict(source=source,contrast=sid,original=names[i],key=a['key'] if a else None,molecular_key=a['mol'] if a else None,complete_positive=bool(valid[i])))
        if a and valid[i]:groups.setdefault(a['key'],[]).append(i)
        if a and a['mol'] and valid[i]:mols.setdefault(a['mol'],[]).append(i)
    # Avoid summing a coarse parent and its annotated children.
    groups={k:ix for k,ix in groups.items() if not (len(ix)>1 and len({ann[i]['mol'] is None for i in ix})>1)}
    def aggregate(gs):return {k:np.r_[q[:,ix].sum(axis=1),c[:,ix].sum(axis=1)] for k,ix in gs.items()}
    return dict(source=source,id=sid,target=target,context=context,parents=aggregate(groups),mols=aggregate(mols),mol_meta={k:ann[ix[0]] for k,ix in mols.items()},nq=len(q),nc=len(c),qn=qn,cn=cn,paired=paired,mapping=mapping)

def load():
    refs=[];queries=[]
    for sheet,short in [('gene trap 80%','trap'),('deletion 80%','deletion')]:
        x=pd.read_csv(PROJECT/f'phase2/data/processed/spiegel_{short}_samples.csv');names=list(x.columns[8:]);mat=x.iloc[:,8:].to_numpy(float)
        for (gene,clone),_ in x[~x.gene.isin(['WT','AAVS1_Con'])].groupby(['gene','clone']):
            qi=(x.gene.eq(gene)&x.clone.eq(clone)).to_numpy();ci=x.gene.eq('AAVS1_Con').to_numpy();refs.append(contrast('spiegel_2022',sheet+'|'+gene+'|'+clone,gene,names,mat[qi],mat[ci],x.ID[qi].tolist(),x.ID[ci].tolist(),'HCT116;'+sheet))
    x=pd.read_excel(PROJECT/'phase2/data/source/aeh9771_table_s9.xlsx',sheet_name='Invitro#2.all.lipid_conc');a=pd.read_csv(PROJECT/'phase2/results/neural_sample_metadata.csv').set_index('local_sample_id').loc[x.columns[1:]];names=x.LipidIon.tolist();mat=x.iloc[:,1:].to_numpy(float).T
    for age in a.age.unique():
        for gene in ['Agpat3','Elovl5','Fads2','Mboat2','Pla2g4e']:
            qi=((a.condition==gene+' KO')&(a.age==age)).to_numpy();ci=((a.condition=='Control')&(a.age==age)).to_numpy();qn=[s.split('_')[0] for s in a.index[qi]];cn=[s.split('_')[0] for s in a.index[ci]];assert qn==cn and len(qn)==4
            queries.append(contrast('neural_nsc_2026','neural|'+gene.upper()+'|'+age.split()[0],gene.upper(),names,mat[qi],mat[ci],qn,cn,'mouse NSC;'+age,True))
    x=pd.read_excel(PROJECT/'phase2/data/source/GLIA-71-1120-s001.xlsx',header=None).iloc[4:];names=x.iloc[:,1].tolist();mat=x.iloc[:,2:].to_numpy(float).T;assert mat.shape==(13,532)
    queries.append(contrast('glia_cers2_2023','glia_cers2|brain','CERS2',names,mat[6:],mat[:6],list(range(7)),list(range(6)),'mouse oligodendrocyteKO brain'))
    return refs,queries

def effects(values,obj):
    q=values[:obj['nq']];c=values[obj['nq']:];ef=q.mean(axis=0)-c.mean(axis=0)
    if obj['paired']:
        assert obj['qn']==obj['cn'];se=(q-c).std(axis=0,ddof=1)/np.sqrt(len(q))
    else:se=np.sqrt(q.var(axis=0,ddof=1)/len(q)+c.var(axis=0,ddof=1)/len(c))
    return ef,se

def transform(obj,parent_keys,mol_keys):
    out={};labels={};weights={}
    def put(m,rows,ls,w=None):
        if not rows:return
        out[m]=np.column_stack(rows);labels[m]=ls;weights[m]=np.ones(len(rows)) if w is None else np.array(w)
    pp=obj['parents'];mm=obj['mols'];classes={};clcounts={}
    put('species_log_response',[np.log2(pp[k]) for k in parent_keys],parent_keys)
    for cls in sorted({properties(k)['class'] for k in parent_keys}):
        kk=[k for k in parent_keys if properties(k)['class']==cls]
        if len(kk)>=2:classes[cls]=np.sum([pp[k] for k in kk],axis=0);clcounts[cls]=len(kk)
    put('class_log_response',[np.log2(v) for v in classes.values()],list(classes))
    cr=[(s,p) for s,p in RULES if s in classes and p in classes];put('class_reaction_logratio',[np.log2(classes[p]/classes[s]) for s,p in cr],[s+'->'+p for s,p in cr])
    pool={};bycarrier={}
    for k in mol_keys:
        for ac,count in Counter(obj['mol_meta'][k]['acyl']).items():
            pool[ac]=pool.get(ac,0)+count*mm[k];cc=(obj['mol_meta'][k]['cls'],ac);bycarrier[cc]=bycarrier.get(cc,0)+count*mm[k]
    acs=sorted(pool);put('bound_acyl_log_response',[np.log2(pool[ac]) for ac in acs],[f'{c}:{d}' for c,d in acs]);ar=[];al=[]
    for c,d in acs:
        for dc,dd,typ in [(2,0,'elongation_associated'),(0,1,'desaturation_associated')]:
            dest=(c+dc,d+dd)
            if dest in pool:ar.append(np.log2(pool[dest]/pool[(c,d)]));al.append(f'{typ}|{c}:{d}->{dest[0]}:{dest[1]}')
    put('bound_acyl_reaction_logratio',ar,al)
    rr=[];ll=[];fam=[]
    for cls,ac in sorted(bycarrier):
        c,d=ac
        for dc,dd,typ in [(2,0,'elongation_associated'),(0,1,'desaturation_associated')]:
            dest=(c+dc,d+dd)
            if (cls,dest) in bycarrier:rr.append(np.log2(bycarrier[(cls,dest)]/bycarrier[(cls,ac)]));ll.append(f'{cls}|{typ}|{c}:{d}->{dest[0]}:{dest[1]}');fam.append(cls+'|'+typ)
    if rr:
        counts=Counter(fam);put('carrier_acyl_reaction_logratio',rr,ll,[1/counts[f] for f in fam])
    return out,labels,weights,clcounts

def weightedcos(x,y,w):
    return cosine(np.sqrt(w)*x,np.sqrt(w)*y)

def run():
    files=['scripts/analyze.py','config/protocol.json'];pins={p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in files};freeze=ROOT/'config/freeze.json'
    if freeze.exists():assert json.loads(freeze.read_text())['files']==pins
    else:freeze.write_text(json.dumps(dict(files=pins,utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),status='before multilevel retrieval outcomes;all sources development'),indent=2))
    refs,queries=load();assert len(refs)==33 and len(queries)==11;targets=sorted({r['target'] for r in refs});assert len(targets)==23
    corep=set.intersection(*(set(r['parents']) for r in refs));corem=set.intersection(*(set(r['mols']) for r in refs));out=[];clone_scores=[];feature_rows=[];coverage=[]
    pd.DataFrame([dict(id=o['id'],source=o['source'],target=o['target'],context=o['context'],n_KO=o['nq'],n_control=o['nc'],paired=o['paired'],valid_parent_keys=len(o['parents']),valid_molecular_keys=len(o['mols'])) for o in refs+queries]).to_csv(R/'sample_source_registry.csv',index=False)
    pd.DataFrame([m for o in refs+queries for m in o['mapping']]).to_csv(D/'full_name_mapping_local.csv',index=False)
    for panel in ['matched_panel','native_panel_sensitivity']:
        for q in queries:
            pk=sorted(set(q['parents'])&corep) if panel=='matched_panel' else sorted(q['parents']);mk=sorted(set(q['mols'])&corem) if panel=='matched_panel' else sorted(q['mols']);qv,ql,qw,qc=transform(q,pk,mk);rv={}
            for ref in refs:
                rp=pk if panel=='matched_panel' else sorted(ref['parents']);rm=mk if panel=='matched_panel' else sorted(ref['mols']);rv[ref['id']]=transform(ref,rp,rm)
            for method in MODELS:
                # Native sensitivity still compares only feature coordinates present in every candidate.
                shared=set(ql.get(method,[]))
                for v,l,w,c in rv.values():shared&=set(l.get(method,[]))
                keys=sorted(shared);ok=len(keys)>=CFG['minimum_features'][method];nparent=len(pk);nmol=len(mk)
                coverage.append(dict(query_id=q['id'],target=q['target'],source=q['source'],panel=panel,method=method,n_features=len(keys),eligible=ok,query_parent_panel=nparent,query_molecular_panel=nmol,reference_core_parent=len(corep),reference_core_molecular=len(corem),positive_available=q['target'] in targets))
                if ok:
                    ix=[ql[method].index(k) for k in keys];qz=qv[method][:,ix];qe,qs=effects(qz,q);ww=qw[method][ix]
                    if method=='carrier_acyl_reaction_logratio':
                        fam=['|'.join(k.split('|')[:2]) for k in keys];ct=Counter(fam);ww=np.array([1/ct[f] for f in fam])
                    for k,ef,se in zip(keys,qe,qs):feature_rows.append(dict(query_id=q['id'],target=q['target'],source=q['source'],panel=panel,method=method,feature=k,effect=ef,SE=se,scope='samplelogratio;boundacylnotfreeFA;NSCpaired'))
                per_target={t:[] for t in targets}
                for ref in refs:
                    if ok:
                        v,l,w,c=rv[ref['id']];ii=[l[method].index(k) for k in keys];re,rse=effects(v[method][:,ii],ref);s=weightedcos(qe,re,ww)
                    else:s=np.nan
                    per_target[ref['target']].append(s);clone_scores.append(dict(query_id=q['id'],target=q['target'],query_source=q['source'],reference_id=ref['id'],reference_target=ref['target'],panel=panel,method=method,similarity=s,n_features=len(keys)))
                score=np.array([np.mean(per_target[t]) for t in targets]);row=dict(query_id=q['id'],target=q['target'],query_source=q['source'],reference_source='spiegel_2022',panel=panel,method=method,n_features=len(keys),positive_available=q['target'] in targets,**metric_row(score,np.array(targets),q['target']));out.append(row)
    per=pd.DataFrame(out);cl=pd.DataFrame(clone_scores);per.to_csv(R/'raw_sample_per_query.csv',index=False);cl.to_csv(R/'raw_sample_clone_similarities.csv',index=False);pd.DataFrame(feature_rows).to_csv(D/'all_query_feature_effects_local.csv',index=False);pd.DataFrame(coverage).to_csv(R/'raw_sample_coverage.csv',index=False)
    pd.DataFrame(feature_rows).query("source!='glia_cers2_2023'").to_csv(R/'nsc_class_acyl_effects.csv',index=False)
    rows=[]
    for (panel,m),g in per[per.positive_available].groupby(['panel','method']):
        positive=g.true_similarity;cs=cl[(cl.panel==panel)&(cl.method==m)];cs=cs[cs.query_id.isin(g.query_id)];tg=cs.groupby(['query_id','target','reference_target']).similarity.mean().reset_index();tg['same']=tg.target==tg.reference_target;finite=tg[tg.similarity.notna()]
        rows.append(dict(panel=panel,method=m,queries=len(g),targets=g.target.nunique(),sources=g.query_source.nunique(),same_similarity_mean=positive.mean(),same_similarity_median=positive.median(),negative_same_count=int((positive<0).sum()),different_similarity_mean=tg[~tg.same].similarity.mean(),AUROC=roc_auc_score(finite.same,finite.similarity) if finite.same.nunique()==2 else np.nan,MRR=g.reciprocal_rank.mean(),target_macro_MRR=g.groupby('target').reciprocal_rank.mean().mean(),Top1=g.top1.mean(),Top5=g.top5.mean(),Top10=g.top10.mean(),abstention=g.abstained.mean(),candidate_genes=23))
    pd.DataFrame(rows).to_csv(R/'raw_sample_benchmark.csv',index=False)
    # Independent biological split comparison for the same three levels within Spiegel.
    repro=[]
    for ref in refs:
        v,l,w,c=transform(ref,sorted(corep),sorted(corem))
        for m in MODELS:
            if m not in v or v[m].shape[1]<CFG['minimum_features'][m]:continue
            q=v[m][:3];cc=v[m][3:];vals=[]
            for qi,ci in itertools.product(range(3),range(3)):
                a=q[qi]-cc[ci];b=q[np.arange(3)!=qi].mean(axis=0)-cc[np.arange(3)!=ci].mean(axis=0);vals.append(weightedcos(a,b,w[m]))
            repro.append(dict(query_id=ref['id'],target=ref['target'],method=m,n_features=len(l[m]),median_disjoint_split_cosine=float(np.nanmedian(vals)),splits=9,scope='one median perclone;n3;overlappingsplitsnotindependentstudies;no sharedsplitcontrols'))
    pd.DataFrame(repro).to_csv(R/'multilevel_reproducibility.csv',index=False)
    print('Reference core',len(corep),'parents',len(corem),'molecularkeys');print(pd.DataFrame(rows).round(4).to_string(index=False));print('Withinclone',pd.DataFrame(repro).groupby('method').median_disjoint_split_cosine.median().to_string())

if __name__=='__main__':run()

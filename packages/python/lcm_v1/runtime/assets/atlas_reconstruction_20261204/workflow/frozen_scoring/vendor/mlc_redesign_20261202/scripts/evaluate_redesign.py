from mlc_common import *
from enrichment import signed_background
from scipy.stats import rankdata
from sklearn.metrics import roc_auc_score
from collections import defaultdict

def aggregate(reg,refs,values,endpoint='exact'):
    """Mean profiles within target/source, then equal source means, per evidence view."""
    mp=bc.ortho() if endpoint=='ortholog' else {};sr=reg.iloc[refs];keys=[mp.get(x,x) for x in sr.exact_target_key];vals=np.asarray(values)
    if vals.ndim==1:vals=vals[:,None]
    frame=pd.DataFrame(vals);frame['target']=keys;frame['source']=sr.source_family_id.to_numpy()
    g=frame.groupby(['target','source']).mean().groupby('target').mean().sort_index()
    return g.index.tolist(),g.to_numpy()

def rankfusion(v,groups):
    return ev.safe_mean(np.column_stack([ev.safe_mean(np.column_stack([mr.rankscale(v[:,j]) for j in g]),axis=1) for g in groups]),axis=1)

class Redesigned:
    def __init__(self):
        self.oo,self.reg=load();cfg=json.loads((C/'active_pair_cache.json').read_text());self.z=np.load(PROJECT/cfg['file']);old=np.load(OLD/'data/pair_arrays_v3.npz');self.old=old;self.native=mr.Search(self.reg,old['score'],old['support'],old['module']);self.mp=bc.ortho();self.cache={}
    def scores(self,i,indices,endpoint='exact'):
        key=(i,tuple(indices),endpoint)
        if key in self.cache:return self.cache[key]
        reg=self.reg;refs=[j for j in indices if reg.iloc[j].eligible and reg.iloc[j].primary_genetic_query and reg.iloc[j].source_family_id!=reg.iloc[i].source_family_id];sr=reg.iloc[refs].reset_index(drop=True)
        # Restrict source-balanced baseline to the supplied profile snapshot, not all later profiles from a source.
        native=self.old['score'][i,refs];targets,v=aggregate(reg,refs,native,endpoint);models={'M0_Species':v[:,mr.VM['S1']],'M1_native_available':rankfusion(v,[[mr.VM['S1']],[mr.VM[x] for x in ['C1','C2','C3']],[mr.VM[x] for x in ['A1','A2','A3','A4','A5','A6']]])}
        _,vm=aggregate(reg,refs,self.z['matched'][i,refs],endpoint);models['matched_only_diagnostic']=rankfusion(vm,[[0],[1,2,3],[4,5,6,7,8,9]])
        _,vf=aggregate(reg,refs,self.z['family'][i,refs],endpoint);models['M2_quantification_aware']=rankfusion(vf,[[0],[1],[2]])
        _,vw=aggregate(reg,refs,self.z['wt'][i,refs],endpoint);models['M3_WTCS10']=vw[:,0];models['WTCS20_sensitivity']=vw[:,1]
        rr=ev.safe_mean(self.z['reaction'][i,refs],axis=1);_,vr=aggregate(reg,refs,rr,endpoint);models['M4_reaction_associated']=vr[:,0]
        # Reference-only empirical backgrounds matched by source, perturbation type and support; candidate gene excluded from its own background.
        support=self.z['support'][i,refs];cls=self.z['classes'][i,refs];rawm2=ev.safe_mean(self.z['family'][i,refs],axis=1);raw3=self.z['wt'][i,refs,0];cal=[];nulls=[]
        for raw in [rawm2,raw3,rr]:
            c,n=signed_background(raw,sr,support,cls);cal.append(c);nulls.append(n)
        cal=np.column_stack(cal);_,cv=aggregate(reg,refs,cal,endpoint);models['WTCS10_empirical_signed']=cv[:,1];models['M5_fixed_signed_evidence']=ev.safe_mean(cv,axis=1)
        _,context=aggregate(reg,refs,np.array([float(reg.iloc[j].taxid==reg.iloc[i].taxid) for j in refs]),endpoint);_,sp=aggregate(reg,refs,support,endpoint)
        # Same active-evidence mask as Species; no support from an entirely inactive candidate.
        active=np.isfinite(models['M0_Species']);models['Context_only']=np.where(active,context[:,0],np.nan);models['Support_only']=np.where(active,sp[:,0],np.nan)
        out=dict(targets=targets,models=models,refs=refs,family=vf,raw_M2=ev.safe_mean(vf,axis=1),raw_M3=vw[:,0],raw_M4=vr[:,0],support=sp[:,0],reference_calibration=cal,background_gene_counts=np.column_stack(nulls));self.cache[key]=out;return out

def record(search,i,indices,library,endpoint,rows,ranks,query_details=True):
    q=search.scores(i,indices,endpoint);row=search.reg.iloc[i];truth=search.mp.get(row.exact_target_key,row.exact_target_key) if endpoint=='ortholog' else row.exact_target_key;p=q['targets'].index(truth) if truth in q['targets'] else None
    for method,s in q['models'].items():
        st=ev.rank_stats(s,p);finite=np.isfinite(s);n=int(finite.sum());has=p is not None and finite[p]
        same=s[p] if p is not None else np.nan;failure='open_set' if p is None else 'insufficient_measurement_support' if not has else 'success_Top10' if st['Top10']>=1 else 'negative_same_target' if same<0 else 'nonnegative_but_ranking_failure'
        raw=q['raw_M2'][p] if p is not None and method=='M2_quantification_aware' else np.nan
        rows.append(dict(library=library,query_id=row.profile_id,query_index=i,source=row.source_family_id,target=row.exact_target_key,evaluation_target=truth,method=method,endpoint=endpoint,known_target=p is not None,candidate_genes=len(s),same_score=same,signed_raw_M2_evidence=raw,failure_category=failure,random_Top10=min(1,10/n) if has and n else 0,**st))
        if ranks is not None:
            rank=np.full(len(s),np.nan);inverse=rank.copy();rank[finite]=rankdata(-s[finite]);inverse[finite]=rankdata(s[finite]);wrong=np.array([t!=truth for t in q['targets']])
            for j,t in enumerate(q['targets']):ranks.append(dict(library=library,query_id=row.profile_id,source=row.source_family_id,query_target=truth,method=method,endpoint=endpoint,reference_target=t,score=s[j],rank=rank[j],inverse_rank=inverse[j],same_target=t==truth,shared_parent_mean=q['support'][j]))

def summaries(d):
    rng=np.random.default_rng(20261202);out=[];paired=[]
    for (lib,ep,method),g in d[d.known_target].groupby(['library','endpoint','method']):
        for scope,gg in [('all',g),('exclude_mouse_CERS2',g[g.target.ne('10090|CERS2')])]:
            if not len(gg):continue
            t=gg.groupby('evaluation_target')[['Top1','Top5','Top10','MRR','random_Top10']].mean();src=gg.groupby('source').Top10.mean();b=np.mean(rng.choice(t.Top10.to_numpy(),size=(3000,len(t)),replace=True),axis=1)
            out.append(dict(library=lib,endpoint=ep,method=method,scope=scope,queries=len(gg),targets=len(t),sources=len(src),Top10_hits=gg.Top10.sum(),scorable_positive=int(gg.scorable_positive.sum()),conditional_Top10=gg.loc[gg.scorable_positive,'Top10'].mean(),Top1=gg.Top1.mean(),Top5=gg.Top5.mean(),Top10=gg.Top10.mean(),MRR=gg.MRR.mean(),target_macro_Top10=t.Top10.mean(),source_macro_Top10=src.mean(),macro_CI_low=np.quantile(b,.025),macro_CI_high=np.quantile(b,.975),random_target_macro_Top10=t.random_Top10.mean()))
            if method!='M0_Species':
                base=d[(d.library==lib)&(d.endpoint==ep)&(d.method=='M0_Species')];z=gg.merge(base[['query_id','Top10']],on='query_id',suffixes=('', '_baseline'));tt=z.groupby('evaluation_target').apply(lambda x:(x.Top10-x.Top10_baseline).mean(),include_groups=False);bb=np.mean(rng.choice(tt.to_numpy(),size=(3000,len(tt)),replace=True),axis=1);paired.append(dict(library=lib,endpoint=ep,method=method,scope=scope,target_macro_paired_difference=tt.mean(),CI_low=np.quantile(bb,.025),CI_high=np.quantile(bb,.975),targets=len(tt)))
    pd.DataFrame(out).to_csv(R/'redesigned_accuracy.csv',index=False);pd.DataFrame(paired).to_csv(R/'paired_method_differences.csv',index=False)

def main():
    search=Redesigned();reg=search.reg;rows=[];ranks=[];dev=reg.index[reg.role.ne('reserved_external')].tolist()
    # Same frozen reference snapshots; fixed primary methods, no inner tuning/model selection.
    for label,inds in [('historical308',list(range(308))),('latest336_development',dev)]:
        for i in inds:
            if not(reg.iloc[i].eligible and reg.iloc[i].primary_genetic_query):continue
            record(search,i,inds,label,'exact',rows,ranks if label.startswith('latest') else None)
        print('evaluated',label,flush=True)
    d=pd.DataFrame(rows);d.to_csv(R/'mechanism_aware_per_query.csv',index=False);pd.DataFrame(ranks).to_parquet(R/'complete_positive_inverse_rankings.parquet',index=False);summaries(d)
    # Known-label failure decomposition uses biologically signed scores only; rank fusion sign separately labelled.
    d[d.known_target].groupby(['library','method','failure_category']).size().rename('queries').reset_index().to_csv(R/'failure_categories_before_after.csv',index=False)
    baseline=pd.read_csv(OLD/'results/expanded_islet_v3_development_per_query.csv');old=baseline[(baseline.method=='Species')&(baseline.endpoint=='exact')];check=old.merge(d[(d.library=='latest336_development')&(d.method=='M0_Species')],on='query_id',suffixes=('_old','_new'));assert np.allclose(check.Top10_old,check.Top10_new,equal_nan=True);assert np.allclose(check.same_score_old,check.same_score_new,equal_nan=True)
    print('historical/latest baseline reproduction verified',len(check),flush=True)
    # Orthology remains a separate endpoint; known-positive expanded endpoint queries only, no symbol-only joining.
    ortho=[]
    for i in dev:
        if reg.iloc[i].eligible and reg.iloc[i].primary_genetic_query:record(search,i,dev,'latest336_development','ortholog',ortho,None)
    pd.DataFrame(ortho).to_csv(R/'orthology_per_query.csv',index=False)
    # The 17 original Spiegel queries, fixed inputs and algorithm throughout expansion.
    f=pd.read_csv(FM/'results/failure_mode_per_query.csv');sp=f[f.source.eq('spiegel_2022')].query_index.astype(int).tolist();stress=[];stressrank=[];stage_indices={}
    stages=[('01_LipoGrid',reg.source_family_id.eq('lipogrid_2026')),('02_plus_iSODA',reg.source_family_id.isin(['lipogrid_2026','cabukusta_ltp_2024'])),('03_plus_molecular',reg.source_family_id.isin(['lipogrid_2026','cabukusta_ltp_2024'])|reg.molecular_lipids.gt(0)),('04_full',pd.Series(True,index=reg.index))]
    for label,mask in stages:
        inds=[i for i in dev if mask.iloc[i]];stage_indices[label]=inds
        for i in sp:record(search,i,inds,label,'exact',stress,stressrank)
    # Reverse LG -> Spiegel, then +iSODA, then full. Fixed LG queries with positives in Spiegel.
    spiegel_targets=set(reg.loc[reg.source_family_id.eq('spiegel_2022'),'exact_target_key']);reverse=reg.index[reg.source_family_id.eq('lipogrid_2026')&reg.exact_target_key.isin(spiegel_targets)].tolist()
    for label,sources in [('reverse_Spiegel',['spiegel_2022']),('reverse_plus_iSODA',['spiegel_2022','cabukusta_ltp_2024']),('reverse_full',reg.source_family_id.unique().tolist())]:
        inds=[i for i in dev if reg.iloc[i].source_family_id in sources];stage_indices[label]=inds
        for i in reverse:record(search,i,inds,label,'exact',stress,stressrank)
    pd.DataFrame(stress).to_csv(R/'reference_expansion_stress_test.csv',index=False);pd.DataFrame(stressrank).to_parquet(R/'reference_expansion_complete_rankings.parquet',index=False)
    # Actual top wrong-reference context and raw evidence, not only gene-level rank.
    sr=pd.DataFrame(stressrank);wrong=sr[(sr.method=='M0_Species')&~sr.same_target&sr['rank'].le(5)];wr=[]
    for x in wrong.itertuples():
        qi=int(reg.index[reg.profile_id.eq(x.query_id)][0]);q=search.scores(qi,stage_indices[x.library]);refs=[j for j in q['refs'] if reg.iloc[j].exact_target_key==x.reference_target]
        for j in refs:wr.append(dict(stage=x.library,query_id=x.query_id,wrong_target=x.reference_target,gene_rank=x.rank,gene_score=x.score,reference_id=reg.iloc[j].profile_id,reference_source=reg.iloc[j].source_family_id,profile_cosine=search.old['score'][qi,j,mr.VM['S1']],shared_lipids=search.z['support'][qi,j],query_coverage=search.z['support'][qi,j]/max(1,len(search.oo[qi].get('summary',search.oo[qi]['parents'])))))
    pd.DataFrame(wr).to_csv(R/'stress_test_high_scoring_wrong_references.csv',index=False)
    print('all fixed model evaluations complete',flush=True)
if __name__=='__main__':main()

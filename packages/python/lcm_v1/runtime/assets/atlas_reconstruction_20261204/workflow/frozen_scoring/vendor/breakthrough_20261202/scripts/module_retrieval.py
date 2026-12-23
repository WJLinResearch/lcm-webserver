"""Fixed module retrieval; query target is never passed to inference."""
from breakthrough_common import *
from scipy.stats import rankdata
from collections import defaultdict
import warnings
warnings.filterwarnings('ignore',category=RuntimeWarning)
VIEWS=sorted(set(['S1','C1','C2','C3','A1','A2','A3','A4','A5','A6']+sum([x['views'] for x in PROTOCOL['modules'].values()],[])))
MODULES=list(PROTOCOL['modules']);VM={v:i for i,v in enumerate(VIEWS)}
def rankscale(v):
    out=np.full(np.shape(v),np.nan);ok=np.isfinite(v);n=ok.sum()
    if n:out[ok]=1-2*(rankdata(-np.asarray(v)[ok],method='average')-.5)/n
    return out
def arrays(oo):
    path=D/'pair_arrays.npz'
    if path.exists():return np.load(path)['score'],np.load(path)['support'],np.load(path)['module']
    vv=[native(o) for o in oo];n=len(oo);a=np.full((n,n,len(VIEWS)),np.nan);sup=np.zeros((n,n),int);ma=np.full((n,n,len(MODULES),len(VIEWS)),np.nan)
    for i in range(n):
        for j in range(n):
            if i==j or oo[i]['source']==oo[j]['source']:continue
            for f in VIEWS:
                val=compare(vv[i],vv[j],f);a[i,j,VM[f]]=val[0]
                if f=='S1':sup[i,j]=val[1]
            for mi,m in enumerate(MODULES):
                cfg=PROTOCOL['modules'][m]
                for f in cfg['views']:
                    if cfg['classes']:
                        aa={f:restrict_vector(vv[i].get(f),cfg['classes'])};bb={f:restrict_vector(vv[j].get(f),cfg['classes'])};val=compare(aa,bb,f)[0]
                    else:val=a[i,j,VM[f]]
                    ma[i,j,mi,VM[f]]=val
        if i%40==0:print('scores',i,n,flush=True)
    np.savez_compressed(path,score=a,support=sup,module=ma);return a,sup,ma

class Search:
    def __init__(self,reg,a,sup,ma):
        self.reg=reg;self.a=a;self.sup=sup;self.ma=ma;self.mp=ortho();self.modsym={k:symbol_for_module(k) for k in reg.exact_target_key.unique()};self.cache={}
    def query(self,i,allowed,endpoint='exact'):
        key=(i,tuple(sorted(allowed)),endpoint)
        if key in self.cache:return self.cache[key]
        reg=self.reg;sel=reg.eligible.astype(bool)&reg.primary_genetic_query.astype(bool)&reg.source_family_id.isin(allowed)&reg.source_family_id.ne(reg.iloc[i].source_family_id)
        refs=reg.index[sel].to_numpy();fn=lambda k:self.mp.get(k,k) if endpoint=='ortholog' else k
        targets=sorted({fn(reg.iloc[j].exact_target_key) for j in refs});idx={t:j for j,t in enumerate(targets)};raw=np.full((len(targets),len(VIEWS)),np.nan);mods=np.full((len(targets),len(MODULES),len(VIEWS)),np.nan);support=np.full(len(targets),np.nan);species=np.full(len(targets),np.nan);sourcecounts=np.zeros(len(targets),int)
        groups=defaultdict(list);symbols=defaultdict(set)
        for j in refs:
            k=fn(reg.iloc[j].exact_target_key);groups[(k,reg.iloc[j].source_family_id)].append(j);symbols[k].add(self.modsym[reg.iloc[j].exact_target_key])
        by=defaultdict(list);bm=defaultdict(list);bs=defaultdict(list);bc=defaultdict(list)
        for (t,src),js in groups.items():
            by[t].append(ev.safe_mean(self.a[i,js],axis=0));bm[t].append(ev.safe_mean(self.ma[i,js],axis=0));bs[t].append(np.mean(self.sup[i,js]));bc[t].append(float(reg.iloc[js[0]].taxid==reg.iloc[i].taxid))
        for t in targets:
            k=idx[t];raw[k]=ev.safe_mean(np.array(by[t]),axis=0);mods[k]=ev.safe_mean(np.array(bm[t]),axis=0);support[k]=np.mean(bs[t]);species[k]=np.mean(bc[t]);sourcecounts[k]=len(by[t])
        sr=rankscale(raw[:,VM['S1']]);contrib=[[] for t in targets];ms=[];local=np.full((len(targets),len(MODULES)),np.nan);membership=np.array([[bool(symbols[t]&set(PROTOCOL['modules'][m]['genes'])) for m in MODULES] for t in targets])
        for mi,m in enumerate(MODULES):
            use=[VM[f] for f in PROTOCOL['modules'][m]['views']];vv=mods[:,mi,use];ranked=np.column_stack([rankscale(vv[:,j]) for j in range(vv.shape[1])]);e=ev.safe_mean(ranked,axis=1);ok=np.isfinite(e);member=membership[:,mi]&ok;n=int(ok.sum());k=int(member.sum());score=np.nan
            if k>=2 and n>k:
                variance=np.var(e[ok],ddof=1)*(1-k/n)/k
                if variance>1e-14:score=(e[member].mean()-e[ok].mean())/np.sqrt(variance)
            ms.append(score);local[:,mi]=e
            if np.isfinite(score):
                for ti in np.flatnonzero(member):contrib[ti].append(.5*e[ti]+.5*np.tanh(score/2))
        cont=np.array([np.mean(v) if v else np.nan for v in contrib]);hier={}
        for alpha in PROTOCOL['hierarchy']['alpha_candidates']:
            h=sr.copy();ok=np.isfinite(sr)&np.isfinite(cont);h[ok]=(1-alpha)*sr[ok]+alpha*cont[ok];hier[alpha]=h
        # Secondary family means; this can extend support and is not the primary hierarchy.
        fam=[]
        for fs in [['S1'],['C1','C2','C3'],['A1','A2','A3','A4','A5','A6']]:
            fam.append(ev.safe_mean(np.column_stack([rankscale(raw[:,VM[f]]) for f in fs]),axis=1))
        available=ev.safe_mean(np.column_stack(fam),axis=1)
        q=dict(targets=targets,symbols=symbols,raw=raw,species=raw[:,VM['S1']],hier=hier,module_scores=np.array(ms),membership=membership,local=local,available=available,support=support,context=species,sourcecounts=sourcecounts)
        self.cache[key]=q;return q
    def record(self,i,allowed,method,alpha=0,endpoint='exact',rankrows=None):
        q=self.query(i,allowed,endpoint);row=self.reg.iloc[i];key=self.mp.get(row.exact_target_key,row.exact_target_key) if endpoint=='ortholog' else row.exact_target_key;p=q['targets'].index(key) if key in q['targets'] else None
        s=q['species'] if method=='Species' else q['hier'][alpha] if method=='Hierarchy_nested' else q['available'] if method=='Available_view_secondary' else np.where(np.isfinite(q['species']),q['context'] if method=='Context_only' else q['support'],np.nan)
        st=ev.rank_stats(s,p);rec=dict(query_id=row.profile_id,query_index=i,source=row.source_family_id,target=row.exact_target_key,evaluation_target=key,method=method,endpoint=endpoint,known_target=p is not None,candidate_genes=len(s),same_score=s[p] if p is not None else np.nan,alpha=alpha,**st)
        finite=np.isfinite(s);n=int(finite.sum());has=bool(p is not None and finite[p]);rec['random_Top10']=min(1,10/n) if has and n else 0.;rec['random_MRR']=sum(1/np.arange(1,n+1))/n if has and n else 0.
        if rankrows is not None:
            rk=np.full(len(s),np.nan);rk[finite]=rankdata(-s[finite]);inv=np.full(len(s),np.nan);inv[finite]=rankdata(s[finite])
            rankrows.extend(dict(query_id=row.profile_id,source=row.source_family_id,query_target=key,method=method,endpoint=endpoint,reference_target=t,score=s[j],rank=rk[j],inverse_rank=inv[j],shared_species_mean=q['support'][j],source_support=q['sourcecounts'][j],same_target=t==key) for j,t in enumerate(q['targets']))
        return rec

def objective(rows):
    d=pd.DataFrame(rows);d=d[d.known_target]
    return tuple(d.groupby('evaluation_target')[c].mean().mean() for c in ['Top10','MRR']) if len(d) else (-1.,-1.)
def evaluate(search,indices,label):
    reg=search.reg;indices=set(indices);sources=sorted(reg.loc[list(indices)].source_family_id.unique());records=[];ranks=[];sel=[];module_rows=[]
    for outer in sources:
        train=[s for s in sources if s!=outer];inner=[]
        for i in sorted(indices):
            r=reg.iloc[i]
            if r.source_family_id==outer or not(r.eligible and r.primary_genetic_query):continue
            allowed=[s for s in train if s!=r.source_family_id]
            for alpha in [0,.25,.5]:inner.append(search.record(i,allowed,'Hierarchy_nested',alpha))
        di=pd.DataFrame(inner);known=di[di.known_target] if len(di) else di
        adequate=len(known)>0 and known.evaluation_target.nunique()>=5 and known.source.nunique()>=3
        candidates=[(objective([x for x in inner if x['alpha']==alpha]),-alpha,alpha) for alpha in [0,.25,.5]]
        alpha=max(candidates)[2] if adequate else 0
        sel.append(dict(library=label,outer_source=outer,alpha=alpha,adequate_inner=adequate,inner_objective=str(max(candidates)[0])))
        for i in sorted(indices):
            r=reg.iloc[i]
            if r.source_family_id!=outer or not(r.eligible and r.primary_genetic_query):continue
            for endpoint in ['exact','ortholog']:
                for method in ['Species','Hierarchy_nested','Available_view_secondary','Context_only','Support_only']:
                    rec=search.record(i,train,method,alpha,endpoint,ranks);rec['library']=label;records.append(rec)
            q=search.query(i,train);truth=[m for m,cfg in PROTOCOL['modules'].items() if search.modsym[r.exact_target_key] in cfg['genes']];order=np.argsort(-np.nan_to_num(q['module_scores'],nan=-np.inf));pred=MODULES[order[0]] if np.isfinite(q['module_scores']).any() else ''
            for mi,m in enumerate(MODULES):module_rows.append(dict(library=label,query_id=r.profile_id,source=outer,target=r.exact_target_key,module=m,module_score=q['module_scores'][mi],known_module=m in truth,predicted_top1=m==pred,module_identifiable=bool(truth),correct_top1=pred in truth,eligible_modules=int(np.isfinite(q['module_scores']).sum())))
            for m in truth:
                mask=q['membership'][:,MODULES.index(m)];p=q['targets'].index(r.exact_target_key) if r.exact_target_key in q['targets'] else None;s=np.where(mask,q['species'],np.nan);st=ev.rank_stats(s,p)
                module_rows.append(dict(library=label,query_id=r.profile_id,source=outer,target=r.exact_target_key,module=m,diagnostic='oracle module Species; NOT practical end-to-end',oracle_candidate_count=int(np.isfinite(s).sum()),oracle_rank=st['rank'],oracle_Top1=st['Top1']))
        print('fold',label,outer,'alpha',alpha,flush=True)
    pd.DataFrame(sel).to_csv(R/(label+'_nested_selections.csv'),index=False);pd.DataFrame(records).to_csv(R/(label+'_per_query.csv'),index=False);pd.DataFrame(ranks).to_parquet(R/(label+'_complete_rankings.parquet'),index=False);pd.DataFrame(module_rows).to_csv(R/(label+'_module_prediction.csv'),index=False)
    return pd.DataFrame(records)

def summary(d):
    out=[];rng=np.random.default_rng(20261202)
    for (lib,ep,method),g in d[d.known_target].groupby(['library','endpoint','method']):
        for scope,gg in [('all',g),('exclude_mouse_CERS2',g[g.target.ne('10090|CERS2')])]:
            t=gg.groupby('evaluation_target')[['Top1','Top5','Top10','MRR','random_Top10']].mean();src=gg.groupby('source').Top10.mean();n=len(gg)
            if not n:continue
            boot=np.mean(rng.choice(t.Top10.to_numpy(),size=(3000,len(t)),replace=True),axis=1);sboot=np.mean(rng.choice(src.to_numpy(),size=(3000,len(src)),replace=True),axis=1)
            out.append(dict(library=lib,endpoint=ep,method=method,scope=scope,queries=n,targets=len(t),sources=len(src),scorable_positive=int(gg.scorable_positive.sum()),Top1=gg.Top1.mean(),Top5=gg.Top5.mean(),Top10=gg.Top10.mean(),Top10_hits=float(gg.Top10.sum()),MRR=gg.MRR.mean(),target_macro_Top10=t.Top10.mean(),target_macro_CI_low=np.quantile(boot,.025),target_macro_CI_high=np.quantile(boot,.975),source_macro_Top10=src.mean(),source_macro_CI_low=np.quantile(sboot,.025),source_macro_CI_high=np.quantile(sboot,.975),random_target_macro_Top10=t.random_Top10.mean()))
    pd.DataFrame(out).to_csv(R/'full_library_accuracy_comparison.csv',index=False)

def main():
    freeze('retrieval_code_freeze.json',[Path(__file__),ROOT/'scripts/breakthrough_common.py',C/'module_protocol.json',C/'available_view_secondary.json'],'Before any new-source retrieval outcomes; no target labels in inference; external withheld from all inner/outer development folds')
    oo=pickle.loads((D/'expanded_profiles.pkl').read_bytes());reg=pd.read_csv(R/'updated_reference_registry.csv',dtype={'taxid':str},keep_default_na=False);a,sup,ma=arrays(oo);search=Search(reg,a,sup,ma)
    # Core historical old308 and current323 have immutable indexes; no new refs in those folds.
    dd=[]
    for label,inds in [('historical308',range(308)),('current323',range(323)),('expanded_development',[i for i,r in reg.iterrows() if r.role!='reserved_external'])]:dd.append(evaluate(search,inds,label))
    summary(pd.concat(dd,ignore_index=True));print('development complete; reserved source outcomes not evaluated',flush=True)
if __name__=='__main__':main()

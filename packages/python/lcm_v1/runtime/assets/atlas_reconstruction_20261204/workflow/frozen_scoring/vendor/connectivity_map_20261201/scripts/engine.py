"""Upload and local-search adapter. Same frozen pair rules and source-balanced ranks."""
import evaluate as ev
from lcm import *
from scipy.stats import rankdata
from profiles import contrast,annotate

def pair_objects(q,r):
 qn=native(q);rn=native(r);pk=tuple(sorted(set(q.get('summary',q['parents']))&set(r.get('summary',r['parents']))));mk=tuple(sorted(set(q['mols'])&set(r['mols'])))
 def sub(o,keys,mol):
  v=native(fixed_panel(o,keys,mol));return v
 qp=sub(q,pk,False);rp=sub(r,pk,False)
 qm=sub(q,mk,True) if mk and pool_ok(q) and pool_ok(r) else {};rm=sub(r,mk,True) if mk and pool_ok(q) and pool_ok(r) else {}
 out=[]
 for f in IDS:
  if f=='T2':v=landscape(qn.get('S1'),rn.get('S1'))
  elif f in ['T3','T4']:v=kernel_score(qn.get(f),rn.get(f),f)
  else:
   a,b=(qp,rp) if f.startswith('P_') or f[0]=='C' or f=='S6' else (qm,rm) if f[0] in 'FAD' else (qn,rn)
   v=dot_score(a.get(f),b.get(f),f)
  out.append(v)
 return out,len(pk),len(mk)

def aggregate(scores,reg):
 targets=sorted(reg.exact_target_key.unique());by={t:[] for t in targets};ranks={t:[] for t in targets}
 for src,g in reg.groupby('source_family_id'):
  genes=sorted(g.exact_target_key.unique());v=np.array([ev.safe_mean(scores[g.index[g.exact_target_key.eq(t)]],axis=0) for t in genes]);p=np.full(v.shape,np.nan)
  for j in range(len(IDS)):
   good=np.isfinite(v[:,j]);n=good.sum()
   if n:p[good,j]=1-2*(rankdata(-v[good,j],method='average')-.5)/n
  for i,t in enumerate(genes):by[t].append(v[i]);ranks[t].append(p[i])
 raw=np.array([ev.safe_mean(np.array(by[t]),axis=0) for t in targets]);x=np.array([ev.safe_mean(np.array(ranks[t]),axis=0) for t in targets]);best=[]
 for t in targets:
  a=np.array(ranks[t]);p=(1-a)/2;n=np.isfinite(p).sum(axis=0);lo=np.nanmin(p,axis=0);best.append(1-2*np.minimum(1,lo*n))
 return dict(targets=targets,raw=raw,x=x,best=np.array(best),valid=np.isfinite(x).any(axis=1),positive=None)

def load_model(path=None):
 m=json.loads((path or ROOT/'config/deployment_frozen_config.json').read_text())
 if 'coef' in m:m['coef']=np.array(m['coef'])
 return m

def parse_input(df,mode='log2FC',controls=None,treatments=None,quantification='relative_intensity_proxy'):
 df=df.copy();df.columns=[str(c).strip() for c in df.columns];col={c.lower():c for c in df.columns}
 lipid=col.get('lipid',col.get('lipid_name'))
 if lipid is None:raise ValueError('需要 lipid 欄位。')
 names=df[lipid].astype(str).str.strip().tolist();anns=[annotate(n) for n in names];valid=[a for a in anns if a]
 if not valid:raise ValueError('沒有可辨識脂質；請使用 PC 34:1 或 PC 16:0_18:1 等支援名稱。')
 if mode=='log2FC':
  fc=col.get('log2fc')
  if fc is None:raise ValueError('需要 log2FC 欄位。')
  vals=pd.to_numeric(df[fc],errors='coerce').to_numpy(float);groups={}
  for a,v in zip(anns,vals):
   if a and np.isfinite(v):groups.setdefault(a['key'],[]).append(v)
  # LogFC of duplicate molecular annotations cannot be summed to a parent response.
  if any(len(v)>1 for v in groups.values()):raise ValueError('多列映射至相同 sum-composition，只有 log2FC 無法加總；請上傳原始樣本量或先提供無歧義單一標註。')
  o=dict(id='uploaded',source='uploaded',target='unknown',parents={},mols={},mol_meta={},nq=None,nc=None,qn=[],cn=[],paired=False,context='user uploaded summary',summary={k:v[0] for k,v in groups.items()},summary_only=True,quantification='summary_transformed_response',unit='log2FC',ptype='unknown')
 else:
  if mode=='quantities':
   controls=[col.get('control')];treatments=[col.get('treatment')]
  if not controls or not treatments or None in controls+treatments:raise ValueError('指定 control / treatment 欄或樣本矩陣分組。')
  if set(controls)&set(treatments):raise ValueError('Control 和 treatment 樣本不可重疊。')
  if any(c not in df for c in controls+treatments):raise ValueError('樣本名稱與欄位不符。')
  q=df[treatments].apply(pd.to_numeric,errors='coerce').to_numpy(float).T;c=df[controls].apply(pd.to_numeric,errors='coerce').to_numpy(float).T
  o=contrast('uploaded','uploaded','unknown',names,q,c,treatments,controls,'user uploaded;unpaired')
  o.update(summary_only=False,unit='user supplied',quantification=quantification,ptype='unknown')
 o['upload_audit']=dict(input_rows=len(df),recognized_rows=len(valid),eligible_parent_lipids=len(o.get('summary',o['parents'])),explicit_molecular_lipids=len(o['mols']),zero_handling='No pseudocount/imputation; quantitative features with nonpositive or missing sample values excluded',quantification=o['quantification'])
 return o

def search(o,model=None,exclude_sources=(),taxid='',sources=(),context='',include_drugs=True):
 reg=pd.read_csv(R/'updated_reference_registry.csv',keep_default_na=False,dtype={'taxid':str});reg=reg[reg.eligible.astype(bool)&~reg.source_family_id.isin(exclude_sources)]
 if not include_drugs:reg=reg[reg.primary_genetic_query.astype(bool)]
 if taxid:reg=reg[reg.taxid.eq(str(taxid))]
 if sources:reg=reg[reg.source_family_id.isin(sources)]
 if context:reg=reg[reg.context.str.contains(context,case=False,regex=False)]
 if reg.empty:raise ValueError('篩選後沒有 reference。')
 reg=reg.reset_index(drop=True);rows=[];profiles=[];vectors=[]
 for _,r in reg.iterrows():
  vals,np_,nm=pair_objects(o,objects()[int(r.profile_index)]);vectors.append([v[0] for v in vals]);profiles.append(dict(reference_id=r.profile_id,target=r.exact_target_key,source=r.source_family_id,context=r.context,perturbation_type=r.perturbation_type,shared_lipids=np_,shared_molecular=nm,species_similarity=vals[IDS.index('S1')][0]))
  for fid,v in zip(IDS,vals):rows.append(dict(reference_id=r.profile_id,target=r.exact_target_key,source=r.source_family_id,fingerprint_id=fid,similarity=v[0],shared_features=v[1],query_coverage=v[2],reference_coverage=v[3],status=v[4],supporting_features=v[5],conflicting_features=v[6]))
 a=np.array(vectors);model=model or load_model();q=aggregate(a,reg);qi=aggregate(-a,reg);s=ev.score(q,model);si=ev.score(qi,model)
 def ranking(ss,inverse=False):
  finite=np.isfinite(ss);ranks=np.full(len(ss),np.nan)
  if finite.any():ranks[finite]=rankdata(-ss[finite])
  output=[]
  for i,t in enumerate(q['targets']):
   rr=reg[reg.exact_target_key.eq(t)];d=dict(target=t,score=float(ss[i]),rank=float(ranks[i]),source_count=rr.source_family_id.nunique(),reference_count=len(rr),contexts='; '.join(rr.context.unique()),scorable=bool(finite[i]),direction='inverse' if inverse else 'similar')
   d.update({f+' raw similarity':float(q['raw'][i,j]) for j,f in enumerate(IDS)})
   output.append(d)
  return pd.DataFrame(output).sort_values(['rank','target'],na_position='last')
 return dict(positive=ranking(s),inverse=ranking(si,True),profiles=pd.DataFrame(profiles),fingerprints=pd.DataFrame(rows),audit=o.get('upload_audit',dict(input_profile=o['id'],source=o['source'],eligible_parent_lipids=len(o.get('summary',o['parents'])),explicit_molecular_lipids=len(o['mols']))),model=model['algorithm'])

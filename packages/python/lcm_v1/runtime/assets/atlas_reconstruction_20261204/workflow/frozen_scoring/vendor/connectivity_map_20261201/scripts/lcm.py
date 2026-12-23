import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
from pathlib import Path
import sys,json,pickle,hashlib,functools,datetime
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1];PROJECT=ROOT.parent;R=ROOT/'results';D=ROOT/'data'
sys.path.insert(0,str(PROJECT/'summary_transport_20261130/scripts'))
import common as legacy
from proxy import extract_proxy,PIDS,eligible_single
from additional_repro import tcell
from cers2_validation import load as ASO
from new_validation import load_targeted
extract=legacy.extract;restricted=legacy.restricted;fixed_panel=legacy.fixed_panel;properties=legacy.properties
IDS=legacy.IDS+PIDS;MIN={**legacy.QCFG['minimum_features'],**legacy.CFG['minimum_features']}
FAMILIES={'G1':['S1','S2','S6'],'G2':['C1','C2','C3','P_Cmean','P_Cmedian','P_Cratio','P_Cratio_median'],'G3':['S3','S4','S5'],'G4':['F1','F2','F3','F4','F5','F6','P_Fmean','P_Fmedian','P_F2','P_F2_median','P_F3','P_F3_median'],'G5':['A1','A2','A3','A4','A5','A6','D1','D2','D3','P_A1','P_A2','P_A3','P_D2'],'G6':['T1','T2','T3','T4']}
FID_FAMILY={f:g for g,fs in FAMILIES.items() for f in fs}
SOURCE_META={
 'spiegel_2022':dict(organism='Homo sapiens',taxid='9606',context='HCT116',DOI='10.1038/s41598-022-14690-0'),
 'lipogrid_2026':dict(organism='unresolved;author metadata pending',taxid='unresolved',context='spatial CRISPR-MALDI;cellline unverified',DOI='10.64898/2026.08.12.744385'),
 'cabukusta_ltp_2024':dict(organism='Homo sapiens',taxid='9606',context='MelJuSo',DOI='10.1038/s41467-024-47849-4;verify original DOI in prior registry'),
 'elovl6_pancreas_2025':dict(organism='Homo sapiens',taxid='9606',context='T3M4',DOI='10.1038/s41467-025-56894-8'),
 'neural_nsc_2026':dict(organism='Mus musculus',taxid='10090',context='primary NSC;young/old;donor paired',DOI='10.1126/sciadv.aeh9771'),
 'cers2_18tissues_2025':dict(organism='Mus musculus',taxid='10090',context='18tissues onefamily',DOI='10.1016/j.jlr.2025.100832'),
 'glia_cers2_2023':dict(organism='Mus musculus',taxid='10090',context='oligodendrocyteKO brain',DOI='10.1002/glia.24329'),
 'il10_cers2_bmdm_2024':dict(organism='Mus musculus',taxid='10090',context='BMDM;control genotype hold',DOI='10.1038/s41586-024-07098-5'),
 'scd2_tcell_2021':dict(organism='Mus musculus',taxid='10090',context='primary Th1;2 biologicalreplicates',DOI='10.1038/s42003-021-02310-y'),
 'fads2_leydig_2022':dict(organism='Mus musculus',taxid='10090',context='liver/testis/Leydig;WT-normalized per species',DOI='10.1038/s42003-022-03972-y'),
 'cers2_ASO_2021':dict(organism='Mus musculus',taxid='10090',context='liver;5mice/arm;7day/35day',DOI='10.1016/j.ymthe.2021.08.021')}

@functools.lru_cache(maxsize=1)
def objects():
 p=D/'development_profiles.pkl'
 if p.exists():return pickle.loads(p.read_bytes())
 oo=legacy.objects()+tcell()+ASO()[0]+load_targeted()[0]
 for o in oo:
  o.setdefault('ptype','KO');o.setdefault('unit','relative intensity');o.setdefault('quantification','relative_intensity_proxy');o.setdefault('summary_only',False);o['eligible']=o['source']!='il10_cers2_bmdm_2024';o['role']='development';o.setdefault('scientific_status','eligible_development')
 assert len({o['id'] for o in oo})==len(oo)==308
 p.write_bytes(pickle.dumps(oo));return oo

def source_metadata():
 out={k:dict(v) for k,v in SOURCE_META.items()};p=R/'verified_source_metadata.json'
 if p.exists():
  for k,v in json.loads(p.read_text()).items():out[k].update(v)
 return out

def target_key(o):return source_metadata()[o['source']]['taxid']+'|'+o['target']
def pool_ok(o):return not o.get('summary_only') and not o['quantification'].startswith('species_specific_normalization')
def strip(v):return {f:{'keys':tuple(a['keys']),'e':a['e'],'n_measurements':a.get('n_measurements',0)} for f,a in v.items()}

def native(o):
 v=extract(o);v.update(extract_proxy(o))
 if not pool_ok(o):v={f:a for f,a in v.items() if f[0] not in 'CFAD'}
 return strip(v)

@functools.lru_cache(maxsize=400)
def native_index(i):return native(objects()[i])

@functools.lru_cache(maxsize=200)
def subset_index(i,kind,keys):
 o=objects()[i];sub=fixed_panel(o,keys,kind=='molecular');v=extract(sub);v.update(extract_proxy(sub))
 if not pool_ok(o):v={f:a for f,a in v.items() if f[0] not in 'CFAD'}
 return strip(v)

def dot_score(a,b,fid,explain=False):
 if not a or not b:return np.nan,0,0.,0.,'missing_measurement','', ''
 common=sorted(set(a['keys'])&set(b['keys']));n=len(common)
 if n<MIN[fid]:return np.nan,n,n/max(1,len(a['keys'])),n/max(1,len(b['keys'])),'insufficient_features','', ''
 ip={k:i for i,k in enumerate(a['keys'])};jp={k:i for i,k in enumerate(b['keys'])};x=a['e'][[ip[k] for k in common]];y=b['e'][[jp[k] for k in common]];w=np.ones(n)
 if fid[0] in ['A','D']:
  from collections import Counter
  fam=[k.split('|')[0] for k in common];ct=Counter(fam);w=np.array([1/ct[k] for k in fam])
 den=np.sqrt(np.sum(w*x*x)*np.sum(w*y*y));score=float(np.dot(w*x,y)/den) if den>1e-14 else np.nan;con=w*x*y/den if den>1e-14 else np.zeros(n);order=np.argsort(con);pos=';'.join(common[i] for i in order[-2:][::-1] if con[i]>0);neg=';'.join(common[i] for i in order[:2] if con[i]<0)
 return score,n,n/len(a['keys']),n/len(b['keys']),'eligible' if np.isfinite(score) else 'zero_response_norm',pos,neg

@functools.lru_cache(maxsize=700)
def nodes(keys,fid):
 ds=[]
 for k in keys:
  parts=k.split(' ~ ') if fid=='T4' else [k];ps=[properties(p) for p in parts];ds.append(ps)
 strata=[np.array([f"{p[h]['class']}|{p[h]['linkage']}|{p[h]['oxygen']}" for p in ds]) for h in range(2 if fid=='T4' else 1)];cs=[np.array([p[h]['carbon'] for p in ds],float) for h in range(len(strata))];db=[np.array([p[h]['db'] for p in ds],float) for h in range(len(strata))]
 return strata,cs,db

def gram(ka,kb,fid):
 sa,ca,da=nodes(tuple(ka),fid);sb,cb,db=nodes(tuple(kb),fid);K=np.ones((len(ka),len(kb)))
 for h in range(len(sa)):K*=np.nan_to_num((sa[h][:,None]==sb[h][None,:])*np.exp(-np.abs(ca[h][:,None]-cb[h][None,:])/2-np.abs(da[h][:,None]-db[h][None,:])))
 if fid=='T4':K*=(ca[0]-ca[1])[:,None]==(cb[0]-cb[1])[None,:];K*=(da[0]-da[1])[:,None]==(db[0]-db[1])[None,:]
 return .5*(np.array(ka)[:,None]==np.array(kb)[None,:])+.5*K

@functools.lru_cache(maxsize=70)
def self_gram(keys,fid):return gram(keys,keys,fid)

def kernel_score(a,b,fid):
 if not a or not b or not a['keys'] or not b['keys']:return np.nan,0,0.,0.,'missing_measurement','',''
 ka,kb=a['keys'],b['keys'];K=gram(ka,kb,fid);ia=np.flatnonzero(K.max(axis=1)>=.5*np.exp(-4));ib=np.flatnonzero(K.max(axis=0)>=.5*np.exp(-4));n=min(len(ia),len(ib))
 if n<MIN[fid]:return np.nan,n,len(ia)/len(ka),len(ib)/len(kb),'insufficient_structural_support','',''
 x=a['e'][ia];y=b['e'][ib];xy=K[np.ix_(ia,ib)];xx=self_gram(tuple(ka),fid)[np.ix_(ia,ia)];yy=self_gram(tuple(kb),fid)[np.ix_(ib,ib)];den=np.sqrt(max(0,x@xx@x)*max(0,y@yy@y));s=float(x@xy@y/den) if den>1e-14 else np.nan;con=x*(xy@y)/den if den>1e-14 else np.zeros(len(x));ix=np.argsort(con)
 return s,n,len(ia)/len(ka),len(ib)/len(kb),'eligible' if np.isfinite(s) else 'zero_response_norm',';'.join(ka[ia[i]] for i in ix[-2:][::-1] if con[i]>0),';'.join(ka[ia[i]] for i in ix[:2] if con[i]<0)

def landscape(a,b):
 if not a or not b:return np.nan,0,0.,0.,'missing_measurement','',''
 sa,ca,da=nodes(tuple(a['keys']),'T3');sb,cb,db=nodes(tuple(b['keys']),'T3');gridkeys=tuple(dict.fromkeys(f'{s}|{c}|{d}' for s,c,d in zip(sb[0],cb[0],db[0])));ix=[];seen=set()
 for i,k in enumerate(zip(sb[0],cb[0],db[0])):
  if k not in seen:seen.add(k);ix.append(i)
 gS=sb[0][ix];gC=cb[0][ix];gD=db[0][ix]
 def smooth(s,c,d,e):
  dist=np.abs(gC[:,None]-c[None,:])/2+np.abs(gD[:,None]-d[None,:]);w=np.where((gS[:,None]==s[None,:])&(dist<=2),np.exp(-dist),0);w=np.nan_to_num(w);sup=w.sum(axis=1);return np.divide(w@e,sup,out=np.full(len(sup),np.nan),where=sup>0),sup>0
 x,okx=smooth(sa[0],ca[0],da[0],a['e']);y,oky=smooth(sb[0],cb[0],db[0],b['e']);ok=okx&oky;n=int(ok.sum())
 if n<MIN['T2']:return np.nan,n,n/max(1,len(a['keys'])),n/max(1,len(b['keys'])),'insufficient_structural_support','',''
 den=np.linalg.norm(x[ok])*np.linalg.norm(y[ok]);s=float(x[ok]@y[ok]/den) if den>1e-14 else np.nan
 return s,n,min(1.,n/len(a['keys'])),min(1.,n/len(b['keys'])),'eligible' if np.isfinite(s) else 'zero_response_norm','',''

def pair(i,j):
 q,r=objects()[i],objects()[j];qn= native_index(i);rn=native_index(j);pk=tuple(sorted(set(q.get('summary',q['parents']))&set(r.get('summary',r['parents']))));mk=tuple(sorted(set(q['mols'])&set(r['mols'])));qp=subset_index(i,'parent',pk);rp=subset_index(j,'parent',pk)
 qm=subset_index(i,'molecular',mk) if mk and pool_ok(q) and pool_ok(r) else {};rm=subset_index(j,'molecular',mk) if mk and pool_ok(q) and pool_ok(r) else {};rows=[]
 for fid in IDS:
  if fid=='T2':v=landscape(qn.get('S1'),rn.get('S1'))
  elif fid in ['T3','T4']:v=kernel_score(qn.get(fid),rn.get(fid),fid)
  else:
   aa,bb=(qp,rp) if fid.startswith('P_') or fid[0]=='C' or fid=='S6' else (qm,rm) if fid[0] in 'FAD' else (qn,rn);v=dot_score(aa.get(fid),bb.get(fid),fid)
  rows.append(v)
 return rows,len(pk),len(mk)

def freeze(files):
 p=ROOT/'config/computation_freeze.json';pins={str(f.relative_to(ROOT)):hashlib.sha256(f.read_bytes()).hexdigest() for f in files}
 if p.exists():assert json.loads(p.read_text())['files']==pins,'frozen code mismatch'
 else:p.write_text(json.dumps(dict(files=pins,utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),status='before full-library outcomes; all prior sources development'),indent=2))

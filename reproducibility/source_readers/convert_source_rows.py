"""Portable original-source reader, reusing frozen row/sample bindings.
No cached source quantities are read. Preserves existing technical averaging.
"""
from pathlib import Path
import argparse,json,gzip,re,hashlib,collections
import numpy as np
import pandas as pd
from openpyxl import load_workbook
ap=argparse.ArgumentParser();ap.add_argument('--recipes',type=Path,required=True);ap.add_argument('--sources',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args();a.output.mkdir(parents=True,exist_ok=True);checks=[];cache={};manifest=[]
for file in sorted(a.recipes.glob('*.json.gz')):
 x=json.load(gzip.open(file,'rt'));pid=x['profile_id'];result=dict(profile_id=pid,source_family=x['source_id'],reader=x['reader']);new=[]
 try:
  files=[a.sources/f['file_id']/f['filename'] for f in x['original_files']]
  for p,f in zip(files,x['original_files']):
   if not p.exists():raise ValueError('Original source file unavailable: '+f['file_id']+'/'+f['filename'])
   if hashlib.sha256(p.read_bytes()).hexdigest()!=f['sha256']:raise ValueError('Original source checksum differs; review version before conversion')
  if x['reader']=='spiegel_original_workbook':
   p=files[0];sheet=pid.split('|')[0];key=str(p)+'#'+sheet
   if key not in cache:
    wb=load_workbook(p,read_only=True,data_only=True);ws=wb[sheet];ws.reset_dimensions();it=ws.iter_rows(values_only=True);head=list(next(it));data=list(it);n=max(len(head),max(map(len,data)));head+=['unlabelled_'+str(i) for i in range(len(head),n)];df=pd.DataFrame(data,columns=head);df=df[df.ID.notna()];cache[key]=df.set_index('ID');wb.close()
   d=cache[key];names=list(d.columns[7:]);cols=[v[0] for v in [u['columns'] for u in x['units']]]
   for row in x['rows']:
    name=row['original_name'];new.append(dict(row,source_values=[float(pd.to_numeric(d.loc[c,name],errors='coerce')) for c in cols]))
  elif x['reader']=='original_json_matrix':
   aid=next(iter(re.findall(r'AN\d+',pid)),None);tables=[]
   for p in files:
    if p.suffix!='.json':continue
    if str(p) not in cache:cache[str(p)]=json.loads(p.read_text())
    obj=cache[str(p)];items=list(obj.values()) if isinstance(obj,dict) and 'MS_METABOLITE_DATA' not in obj else obj if isinstance(obj,list) else [obj]
    for t in items:
     if isinstance(t,dict) and 'MS_METABOLITE_DATA' in t and (not aid or t.get('METABOLOMICS WORKBENCH',{}).get('ANALYSIS_ID')==aid):tables.extend(dict(name=z['Metabolite'],data=z,analysis_id=t['METABOLOMICS WORKBENCH']['ANALYSIS_ID']) for z in t['MS_METABOLITE_DATA']['Data'])
     elif isinstance(t,dict) and isinstance(t.get('DATA'),dict) and (not aid or t.get('analysis_id')==aid):tables.append(dict(name=t.get('metabolite_name'),data=t['DATA'],analysis_id=t.get('analysis_id',''),refmet=t.get('refmet_name','')))
   by=collections.defaultdict(list)
   for t in tables:by[t['name']].append(t)
   for row in x['rows']:
    hits=[t['data'] for t in by[row['original_name']] if (not row.get('analysis_id') or t['analysis_id']==row['analysis_id']) and all(c in t['data'] for u in x['units'] for c in u['columns'])]
    if True:
     eligible=[t for t in tables if (not row.get('analysis_id') or t['analysis_id']==row['analysis_id']) and all(c in t['data'] for u in x['units'] for c in u['columns'])]
     pos=int(row['original_row'])-2
     if 0<=pos<len(eligible) and row['original_name'] in [eligible[pos]['name'],eligible[pos].get('refmet')]:hits=[eligible[pos]['data']]
     elif len(hits)!=1:raise ValueError('Original label not uniquely bound: '+row['original_name'])
    values=[]
    for unit in x['units']:
     v=pd.to_numeric(pd.Series([hits[0].get(c) for c in unit['columns']]),errors='coerce').to_numpy(float);valid=np.isfinite(v)&(v>0);values.append(float(v[valid].mean()) if valid.any() else float('nan'))
    new.append(dict(row,source_values=values))
  elif pid.startswith(('cers6_neuron|','cers6_mouse|','development_expansion|ADIPOR2|testis','development_expansion|LPCAT3|')) or pid in ['islet2023|islet','islet2023|INS1E']:
   from frozen_special_readers import capture
   class SourcePandas:
    def __getattr__(self,name):return getattr(pd,name)
    def read_excel(self,path,*args,**kwargs):
     matches=[p for p in files if p.name==Path(path).name]
     if len(matches)!=1:raise ValueError('Frozen workbook path has no unique checksum-verified replacement')
     return pd.read_excel(matches[0],*args,**kwargs)
   cap=capture({'id':pid},SourcePandas())
   assert cap['names']==[r['original_name'] for r in x['rows']], 'Source feature ordering differs from frozen binding'
   for row,v in zip(x['rows'],cap['values']):new.append(dict(row,source_values=[float(z) for z in v]))
  elif x['source_id']=='cabukusta_ltp_2024':
   import zipfile
   key=str(files[0])
   if key not in cache:
    with zipfile.ZipFile(files[0]) as z:cache[key]=pd.read_csv(z.open('measurement_data.csv')).set_index('ID')
   d=cache[key];names=[r['original_name'] for r in x['rows']];v=d[names].div(d[names].sum(axis=1),axis=0)
   for row in x['rows']:new.append(dict(row,source_values=[float(v.loc[u['columns'][0],row['original_name']]) for u in x['units']]))
  elif x['source_id']=='cers2_18tissues_2025':
   tissue=pid.split('|')[-1];d=pd.read_excel(files[0],sheet_name=tissue);d=d[d.iloc[:,0].notna()];v=d.iloc[:,2:].apply(pd.to_numeric,errors='coerce');samples=x['source_spec']['treated']+x['source_spec']['controls']
   for row in x['rows']:
    j=int(row['original_row'])-2;new.append(dict(row,source_values=[float(v.loc[c].iloc[j]) for c in samples]))
  elif x['source_id']=='hela_drugs_2019':
   d=pd.read_excel(files[0],header=2);d=d.dropna(subset=[d.columns[0]]);d=d.set_index(d.columns[0]);cols=x['source_spec']['treated']+x['source_spec']['controls']
   for row in x['rows']:new.append(dict(row,source_values=[float(pd.to_numeric(d.loc[row['original_name'],c],errors='coerce')) for c in cols]))
  elif x['source_id']=='ruiz_acsl1_2019':
   d=pd.read_excel(files[0],header=None);d[0]=d[0].astype(str).str.strip();d=d.set_index(0)
   for row in x['rows']:new.append(dict(row,source_values=pd.to_numeric(d.loc[row['original_name'],list(range(6,10))+list(range(2,6))],errors='coerce').tolist()))
  elif x['source_id']=='adipocyte_GNB1_SCARB2_2025':
   d=pd.read_csv(files[0]);d=d.set_index('Sample');cols=x['source_spec']['treated']+x['source_spec']['controls']
   for row in x['rows']:new.append(dict(row,source_values=[float(pd.to_numeric(d.loc[c].iloc[int(row['original_row'])-1],errors='coerce')) for c in cols]))
  elif x['source_id']=='lpcat4_urothelium_2022':
   d=pd.read_excel(files[0],sheet_name=pid.split('|')[-1]);donors=['Y2486','Y2492','Y2503'];cols=[v+'_KD' for v in donors]+[v+'_D' for v in donors]
   for row in x['rows']:new.append(dict(row,source_values=pd.to_numeric(d.loc[int(row['original_row'])-2,cols],errors='coerce').tolist()))
  elif x['source_id']=='tofa_huh7_2019':
   d=pd.read_excel(files[0]);q=d.GroupName.eq('Huh7 cells + TOFA');c=d.GroupName.eq('Huh7 cells + DMSO');d=pd.concat([d[q],d[c]])
   for row in x['rows']:new.append(dict(row,source_values=pd.to_numeric(d.iloc[:,int(row['original_row'])],errors='coerce').tolist()))
  elif pid=='development_expansion|MBOAT7|HepG2':
   d=pd.read_excel(files[0],header=None)
   def median_cell(value):
    m=re.match(r'\s*([\d.eE+-]+)',str(value));return float(m[1]) if m else float('nan')
   for row in x['rows']:
    j=int(row['original_row'])-1;assert str(d.iat[j,0])==row['original_name'];c=median_cell(d.iat[j,2]);q=median_cell(d.iat[j,3]);new.append(dict(row,response=float(np.log2(q/c)) if np.isfinite([q,c]).all() and min(q,c)>0 else float('nan')))
  elif pid.startswith('PMC7949126|'):
   d=pd.read_excel(files[0]);assert d.Lipid.astype(str).tolist()==[r['original_name'] for r in x['rows']]
   for row,v in zip(x['rows'],pd.to_numeric(d.Log2FC_KOvsWT,errors='coerce')):new.append(dict(row,response=float(v)))
  elif x['source_id'] in ['PMID:25815898','PMID:35614132','PMID:41607683']:
   family=x['source_id'];p=files[0];cols=[c for u in x['units'] for c in u['columns']]
   if family=='PMID:25815898':
    d=pd.read_excel(p,header=None);names=[str(n).replace('phosphatidyl inositol','PI').replace('phosphatidyl ethanolamine','PE').replace('phosphatidyl glycerol','PG') for n in d.iloc[3:,0]];v=d.iloc[3:,[5,6,7,1,2,3]].apply(pd.to_numeric,errors='coerce').to_numpy(float)
   else:
    d=pd.read_excel(p,sheet_name='Table 1 (annotated)' if family=='PMID:41607683' else 0);names=d.iloc[:,5].astype(str).tolist() if family=='PMID:41607683' else [re.sub(r'(?<=\d)-(?=\d+:\d)','_',str(n)) for n in d.Name];v=d[cols].apply(pd.to_numeric,errors='coerce').to_numpy(float)
   assert names==[r['original_name'] for r in x['rows']], 'Workbook name ordering differs from recorded source binding'
   for row,z in zip(x['rows'],v):new.append(dict(row,source_values=z.tolist()))
  elif pid.startswith(('PMC12012646|','PMC12985384|','PMC6876593|')):
   specs=json.loads(Path(__file__).with_name('source_bindings').joinpath('reserved_workbooks.json').read_text())['recipes'];spec=next(s for s in specs if pid.split('|')[0]==s['PMCID']);p=next(p for p in files if p.name==spec['file']);d=pd.read_excel(p,spec['sheet'],header=None);cols=[c for u in x['units'] for c in u['columns']]
   if spec['id']=='HDAC3_IECs':
    names=d.iloc[0,1:].astype(str).tolist();labels=d.iloc[:,0].astype(str).tolist();v=d.iloc[[labels.index(c) for c in cols],1:].apply(pd.to_numeric,errors='coerce').to_numpy(float).T
   else:
    labels=[str(d.iat[spec['experiment_row'],i])+'|'+str(d.iat[spec['sample_row'],i]) for i in range(d.shape[1])] if spec['id']=='STARD10_hPSC' else ['col'+str(i+1)+'_'+str(d.iat[spec['header_row'],i]) for i in range(d.shape[1])];names=d.iloc[spec['first_data_row']:,0].astype(str).tolist();v=d.iloc[spec['first_data_row']:,[labels.index(c) for c in cols]].apply(pd.to_numeric,errors='coerce').to_numpy(float)
   # Reuse frozen included source-feature labels, never recover rejected values
   # by matching the already prepared numerical profile.
   for row in x['rows']:
    hits=[i for i,n in enumerate(names) if n==row['original_name']];assert len(hits)==1,'Source workbook label not unique: '+row['original_name'];z=v[hits[0]].copy();n=row['original_name'];exclude=bool(re.match(r'^(?:Cer|dhCer|MHC|DHC|GM3)\s+(?:[12]?\d):\d+(?:$|\s)',n,re.I) or re.search(r'\+[12](?:$|\s)',n));z[:]=np.nan if exclude else z;new.append(dict(row,source_values=z.tolist()))
  elif pid.startswith('PMC13181748|'):
   p=next(p for p in files if p.name.endswith('supplement-2.xlsx'));d=pd.read_excel(p,header=None);labels=d.iloc[1:,3].astype(str)+'|'+d.iloc[1:,4].astype(str);labels=labels.tolist();names=d.iloc[0,7:].astype(str).tolist();cols=[c for u in x['units'] for c in u['columns']];v=d.iloc[[labels.index(c)+1 for c in cols],7:].apply(pd.to_numeric,errors='coerce').to_numpy(float).T*0.001
   assert names==[r['original_name'] for r in x['rows']]
   for row,z in zip(x['rows'],v):new.append(dict(row,source_values=z.tolist()))
  elif pid.startswith('PMC11814332|'):
   spec=json.loads(Path(__file__).with_name('source_bindings').joinpath('cers6_workbook.json').read_text())['contrasts'][0];d=pd.read_excel(files[0],spec['sheet'],header=None);d=d.iloc[spec['start']:spec['end']];names=['Cer '+str(n) for n in d.iloc[:,1]];assert names==[r['original_name'] for r in x['rows']];n=spec['n'];v=d.iloc[:,list(range(2+n,2+2*n))+list(range(2,2+n))].apply(pd.to_numeric,errors='coerce').to_numpy(float)
   for row,z in zip(x['rows'],v):new.append(dict(row,source_values=z.tolist()))
  elif x['source_id']=='DECR2_prostate_2024':
   sh=pid.split('|')[-1]+' lipids (quant)';d=pd.read_excel(files[0],sh,header=1);assert d.Lipids.astype(str).tolist()==[r['original_name'] for r in x['rows']]
   for row,v in zip(x['rows'],pd.to_numeric(d.LogFC,errors='coerce')):new.append(dict(row,response=float(v)))
  elif x['source_id']=='fads2_leydig_2022':
   tissue=pid.split('|')[-1];d=pd.read_excel(files[0],'Fig4' if tissue=='Leydig' else 'Fig2',header=None)
   blocks={'Liver':[(range(2,14),1,list(range(2,5)),list(range(5,8))),(range(2,14),9,list(range(10,13)),list(range(13,16)))],'Testis':[(range(19,31),1,list(range(2,6)),list(range(6,10))),(range(19,31),11,list(range(12,16)),list(range(16,20)))],'Leydig':[(range(2,11),1,list(range(2,5)),list(range(5,8))),(range(2,11),9,list(range(10,13)),list(range(13,16)))]}[tissue];names=[];values=[]
   for rr,col,ci,qi in blocks:
    for j in rr:
     if j>=len(d):continue
     n=str(d.iloc[j,col]).strip()
     if not n.startswith(('PC ','PE ')):continue
     names.append(re.sub(r'n-\d+','',n));values.append(pd.to_numeric(d.iloc[j,qi+ci],errors='coerce').tolist())
   assert names==[r['original_name'] for r in x['rows']]
   for row,z in zip(x['rows'],values):new.append(dict(row,source_values=z))
  elif x['source_id']=='glia_cers2_2023':
   d=pd.read_excel(files[0],header=None).iloc[4:];assert list(d.iloc[:,1])==[r['original_name'] for r in x['rows']]
   v=d.iloc[:,2:].to_numpy(float).T;v=np.concatenate([v[6:],v[:6]]).T
   for row,z in zip(x['rows'],v):new.append(dict(row,source_values=z.tolist()))
  elif x['source_id']=='ruiz_scd_2022':
   gene=pid.split('|')[-1];sh='Fig.6E-F & S8N' if gene in ['S1PR3','SREBF1'] else 'Fig.S7I-L Lipidomics' if gene=='PPARA' else 'Fig.6C-D & S8M';d=pd.read_excel(files[0],sh,header=None);cols=(list(range(11,14)) if gene=='S1PR3' else list(range(17,20)))+list(range(2,5)) if gene in ['S1PR3','SREBF1'] else [int(re.search(r'\d+',str(c))[0]) for c in x['source_spec']['treated']+x['source_spec']['controls']];names=d.iloc[:,1].astype(str).str.strip()
   panel=d[names.str.match(r'^(PC|PE) \d+:\d+/\d+:\d+$')];assert panel.iloc[:,1].astype(str).str.strip().tolist()==[r['original_name'] for r in x['rows']]
   for row,z in zip(x['rows'],panel[cols].apply(pd.to_numeric,errors='coerce').to_numpy(float)):new.append(dict(row,source_values=z.tolist()))
  elif x['source_id']=='cers2_ASO_2021':
   suffix='mmc3.xlsx' if 'short7day' in pid else 'mmc5.xlsx';p=next(p for p in files if p.name.endswith(suffix));d=pd.read_excel(p,header=None);v=d.iloc[2:,4:].apply(pd.to_numeric,errors='coerce').to_numpy(float).T;v=np.concatenate([v[5:],v[:5]]).T;assert len(v)==len(x['rows'])
   for row,z in zip(x['rows'],v):new.append(dict(row,source_values=z.tolist()))
  elif x['source_id']=='scd2_tcell_2021':
   d=pd.read_excel(files[0],'Integration',header=None);labels=d.iloc[1,2:].astype(str).tolist();cols=[labels.index(c)+2 for c in x['source_spec']['treated']+x['source_spec']['controls']];assert d.iloc[2:,0].astype(str).tolist()==[r['original_name'] for r in x['rows']]
   for row,z in zip(x['rows'],d.iloc[2:,cols].apply(pd.to_numeric,errors='coerce').to_numpy(float)):new.append(dict(row,source_values=z.tolist()))
  elif x['source_id']=='neural_nsc_2026':
   d=pd.read_excel(files[0],'Invitro#2.all.lipid_conc');meta=pd.read_csv(Path(__file__).with_name('neural_sample_metadata.csv')).set_index('local_sample_id').loc[d.columns[1:]];gene,age=pid.split('|')[1:];q=meta.condition.str.upper().eq(gene+' KO')&meta.age.str.startswith(age);c=meta.condition.eq('Control')&meta.age.str.startswith(age);cols=list(meta.index[q])+list(meta.index[c]);assert d.LipidIon.tolist()==[r['original_name'] for r in x['rows']]
   for row,z in zip(x['rows'],d[cols].to_numpy(float)):new.append(dict(row,source_values=z.tolist()))
  elif x['source_id']=='palmgren_adipor2_adipocyte_2023':
   letter,group=pid.split('|')[-1].split('_',1);sh={'A':'Appendix B, Table 1A','C':'Appendix B, Table 1C','F':'Appendix B, Table 1F','G':'Appendix B Table 1G'}[letter];d=pd.read_excel(files[0],sh);d.columns=[str(c).strip() for c in d];g=d.Genotype.astype(str).str.lower().str.replace('-','',regex=False).str.strip();mask=d['Treatment' if 'Treatment' in d else 'Tissue'].eq(group);v=pd.concat([d[mask & g.str.contains('knockout')],d[mask & g.eq('wildtype')]])
   def norm(n):
    n=' '.join(str(n).split());m=re.fullmatch(r'([A-Z]+) (\d+:\d+) (\d+:\d+)',n)
    if m:return m[1]+' '+m[2]+'_'+m[3]
    m=re.fullmatch(r'(\d+:\d+) (\d+:\d+) ([A-Z]+)',n)
    if m:return m[3]+' '+m[1]+'_'+m[2]
    m=re.fullmatch(r'(\d+:\d+) (LPC|LPE)',n)
    if m:return m[2]+' '+m[1]
   for row in x['rows']:
    cols=[c for c in d if norm(c)==row['original_name']];assert len(cols)==1,'No unique original Palmgren column: '+row['original_name'];new.append(dict(row,source_values=pd.to_numeric(v[cols[0]],errors='coerce').tolist()))
  elif pid=='islet2023|islet_untargeted_summary':
   d=pd.read_excel(files[0],'SFigure 1',header=None)
   for row in x['rows']:
    j=int(row['original_row'])-1;assert str(d.iat[j,0])==row['original_name'];new.append(dict(row,response=float(pd.to_numeric(d.iat[j,2],errors='coerce'))))
  elif x['kind']=='samples' and any(p.suffix in ['.tsv','.txt','.csv'] for p in files):
   tables=[];required=[c for u in x['units'] for c in u['columns']]
   for p in files:
    if p.suffix not in ['.tsv','.txt','.csv']:continue
    d=pd.read_csv(p,sep=',' if p.suffix=='.csv' else '\t');d=d.rename(columns={n:re.sub(r'^Sample \[(.*)\]$',r'\1',str(n)) for n in d})
    if set(required)<=set(d):tables.append(d)
   if not tables:raise ValueError('No original table with frozen sample columns')
   used=collections.Counter()
   for row in x['rows']:
    aid=row.get('analysis_id','');candidates=[]
    for p in files:
     if p.suffix not in ['.tsv','.txt','.csv'] or (aid and not p.name.endswith(aid)):continue
     ck=('text_table',str(p))
     if ck not in cache:
      d=pd.read_csv(p,sep=',' if p.suffix=='.csv' else '\t');cache[ck]=d.rename(columns={n:re.sub(r'^Sample \[(.*)\]$',r'\1',str(n)) for n in d})
     d=cache[ck]
     if set(required)<=set(d):candidates.append(d)
    # A merged profile retains each original analysis identifier. Without one,
    # require a unique table rather than choosing among measurement channels.
    if len(candidates)!=1:raise ValueError('No unique original table for recorded analysis identifier')
    source_table=candidates[0];namecol=next((c for c in ['metabolite_identification','lipid','Lipid','metabolite_name','Metabolite','original_name'] if c in source_table),None)
    if not namecol:raise ValueError('Original annotation column requires explicit binding')
    matches=source_table[namecol].astype(str).eq(str(row['original_name']));hits=source_table[matches]
    if len(hits)==1:hit=hits.iloc[0]
    else:
     pos=int(row['original_row'])-2
     group=(aid,str(row['original_name']));expected=sum(z.get('analysis_id','')==aid and str(z['original_name'])==str(row['original_name']) for z in x['rows'])
     if len(hits)==expected and used[group]<len(hits):hit=hits.iloc[used[group]];used[group]+=1
     elif 0<=pos<len(source_table) and str(source_table.iloc[pos][namecol])==str(row['original_name']):hit=source_table.iloc[pos]
     else:raise ValueError('Duplicate source feature requires exact original-row binding')
    values=[]
    for u in x['units']:
     v=pd.to_numeric(hit[u['columns']],errors='coerce').to_numpy(float);valid=np.isfinite(v)&(v>0);values.append(float(v[valid].mean()) if valid.any() else float('nan'))
    new.append(dict(row,source_values=values))
  else:raise ValueError('Manual source-specific adapter required; see PROFILE_ADAPTERS.csv')
  x['rows']=new
  for key in ['units','original_files','source_spec','reader']:x.pop(key,None)
  dest=a.output/file.name
  with gzip.open(dest,'wt') as f:json.dump(x,f)
  manifest.append(dict(profile_id=pid,source_family=x['source_id'],filename=file.name,sha256=hashlib.sha256(dest.read_bytes()).hexdigest(),rows=len(new),expected_profile_sha256=x['expected_profile_sha256']))
  result.update(status='PASS_ORIGINAL_SOURCE_ROWS',rows=len(new))
 except Exception as e:result.update(status='MANUAL_REQUIRED',reason=str(e))
 checks.append(result)
(a.output/'MANIFEST.json.gz').write_bytes(gzip.compress(json.dumps({'profiles':manifest}).encode()))
(a.output/'SOURCE_TO_ROWS_RESULTS.json').write_text(json.dumps({'profiles':len(checks),'passed':len(manifest),'checks':checks},indent=2));print({'profiles':len(checks),'original_source_rows_pass':len(manifest)})

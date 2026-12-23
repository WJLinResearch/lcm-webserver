#!/usr/bin/env python3
"""Reconstruct the frozen study contrasts from the actual author workbook."""
from pathlib import Path
import sys,argparse,json,hashlib,csv,urllib.request
R=Path(__file__).resolve().parent
sys.path.insert(0,str(R/'vendor/comprehensive_benchmark_20261203/scripts'))
from cb_common import pd,np
from profiles import contrast
from profile_io import save
from openpyxl import load_workbook
URL='https://ndownloader.figshare.com/files/35886947'
SOURCE_SHA=''

def prepare(path,output,queries):
 wb=load_workbook(path,read_only=True,data_only=True);meta=pd.read_csv(R/'provenance/frozen_profile_metadata.csv',keep_default_na=False,dtype={'taxid':str}).set_index('profile_id');pr=pd.read_csv(R/'provenance/profile_qualification.csv').set_index('profile_id');fp=pd.read_csv(R/'provenance/fingerprint_qualification.csv').set_index(['profile_id','fingerprint_id']);records=[];queries=Path(queries);queries.mkdir(parents=True,exist_ok=True)
 for sheet in ['gene trap 80%','deletion 80%']:
  ws=wb[sheet];ws.reset_dimensions();it=ws.iter_rows(values_only=True);head=list(next(it));data=list(it);maxcols=max(len(head),max(map(len,data)))
  # The original workbook has underspecified worksheet bounds. Read the physical cells.
  if len(head)<maxcols:head+=['unlabelled_'+str(i) for i in range(len(head),maxcols)]
  df=pd.DataFrame(data,columns=head);df=df[df.ID.notna()];names=list(df.columns[8:]);values=df.iloc[:,8:].apply(pd.to_numeric,errors='coerce').to_numpy(float)
  for (gene,clone),_ in df[~df.gene.isin(['WT','AAVS1_Con'])].groupby(['gene','clone']):
   qi=(df.gene.eq(gene)&df.clone.eq(clone)).to_numpy();ci=df.gene.eq('AAVS1_Con').to_numpy();sid=sheet+'|'+gene+'|'+str(clone);o=contrast('spiegel_2022',sid,gene,names,values[qi],values[ci],df.ID[qi].tolist(),df.ID[ci].tolist(),'HCT116;'+sheet);o.update(ptype='KO',unit='mol%',quantification='molar_composition',summary_only=False)
   row=meta.loc[sid].to_dict();p=pr.loc[sid];g=fp.loc[sid];admission=dict(Full=True,Extended=bool(p.extended_qualified),Core=bool(p.core_qualified));masks={'Full':g.index.tolist()}
   for policy in ['Extended','Core']:masks[policy]=[fid for fid,x in g.iterrows() if bool(x.measurement_eligible) and x.tier in (['A'] if policy=='Core' else ['A','B'])]
   records.append(dict(id=sid,target=row['strict_genetic_target'],source='spiegel_2022',genetic_reference=bool(row['eligible_for_experimental_reference'] and row['strict_genetic_target']),profile=o,metadata=row,admission=admission,fingerprints=masks))
   # Wide raw sample input for the same unchanged parser used by the local application.
   if gene in ['HSD17B12','ELOVL5','CERS2']:
    labels=['T'+str(i+1) for i in range(qi.sum())]+['C'+str(i+1) for i in range(ci.sum())];wide=pd.DataFrame(np.r_[values[qi],values[ci]].T,columns=labels);wide.insert(0,'lipid',names)
    stem=sid.replace(' ','_').replace('|','__');wide.to_csv(queries/(stem+'_samples.csv'),index=False)
 save(output,dict(schema='LCM numerical profile library 1',scope='33 source-restricted Spiegel profiles reconstructed from author workbook;not a whole-library benchmark',records=records,source=dict(URL=URL,doi='10.6084/m9.figshare.14775126',sha256=hashlib.sha256(Path(path).read_bytes()).hexdigest(),source_licence='Figshare API licence field unset;article CC BY4;download at user end,not redistributed in this repository')))
 save(queries/'prepared_profiles.json.gz',[r['profile'] for r in records])
 return records

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--workbook');p.add_argument('--download-to');p.add_argument('--output',required=True);p.add_argument('--queries',required=True);a=p.parse_args();path=Path(a.workbook or a.download_to or '')
 if a.download_to and not path.exists():
  path.parent.mkdir(parents=True,exist_ok=True);urllib.request.urlretrieve(URL,path)
 if not path.is_file():raise ValueError('Supply an authorized workbook or --download-to for the public source')
 records=prepare(path,a.output,a.queries);print(json.dumps(dict(profiles=len(records),output=a.output,raw_to_profile=True,no_cached_predictions_used=True),indent=2))
if __name__=='__main__':main()

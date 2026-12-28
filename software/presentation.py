"""Display-only source and terminology annotations, independent of the frozen engine."""
from pathlib import Path
import json,collections,re

def source_context(record, curated):
 label=curated.get('label','')
 if label and label!='Context not specified':return label,'curated presentation metadata'
 raw=str(record['profile'].get('context') or record['metadata'].get('context') or '').strip()
 first=raw.split(';')[0].strip()
 if first.startswith('mouse '):return first[6:].strip(),'original profile context'
 explicit={'T3M4':'T3M4 cells','mouseTh1':'Th1 cells','N43/5':'N43/5 cells','INS1E':'INS1E cells','Testis':'Testis','Leydig':'Leydig cells','breastcancer':'Breast cancer model','human differentiated urothelium':'Differentiated urothelium','46C mouse embryonic stem cells':'46C embryonic stem cells','RCC4 cells':'RCC4 cells'}
 if first in explicit:return explicit[first],'original profile context'
 # An intervention or genotype alone does not establish a tissue/cell type.
 return 'Not reported','not reported in available display metadata'

def enrich_model(model):
 data=json.loads(Path(__file__).with_name('presentation_metadata.json').read_text())
 for row in model.metadata:
  pid=row['id'];source=data['sources'].get(row['source_family'],{});ctx=data['contexts'].get(pid,{})
  record=model.byid[pid];context,basis=source_context(record,ctx)
  name=row['gene'] or str(record['profile'].get('target') or pid.split('|')[-1] or 'Unlabelled perturbation')
  if name=='ELOVL_inhibitor_unspecified':name='ELOVL inhibitor (target unspecified)'
  row.update(display_name=name,context_known=context not in ['—','Not reported'],context_display=context,context_display_basis=basis,species_display=data['species'].get(row['species'],{}).get('label','Species not reported'),source_display=source.get('short_citation') or source.get('name',row['source_family']),perturbation_display=data['perturbations'].get(pid,{}).get('label',row['perturbation']),article_title=source.get('title',''),source_citation=source.get('short_citation',''),source_links=source.get('urls',[]),source_accessions=source.get('accessions',[]))
 duplicates=collections.Counter((x['source_family'],x['display_name'],x['context_display']) for x in model.metadata)
 ordinal={x['id']:i+1 for key in duplicates for i,x in enumerate(sorted((x for x in model.metadata if (x['source_family'],x['display_name'],x['context_display'])==key),key=lambda x:x['id']))}
 for row in model.metadata:
  parts=[row['display_name']]+([row['context_display']] if row['context_known'] else [])
  if duplicates[row['source_family'],row['display_name'],row['context_display']]>1:
   suffix=row['id'].rsplit('|',1)[-1]
   if re.search(r'LCM[_0-9]|__|[a-f0-9]{10,}|baseline_background_primary',suffix):suffix='Profile '+str(ordinal[row['id']])
   parts.append(suffix)
  row['profile_display']=' · '.join(parts)
 repeated=collections.Counter((x['source_family'],x['profile_display']) for x in model.metadata)
 for row in model.metadata:
  if repeated[row['source_family'],row['profile_display']]>1:row['profile_display']+=' · Profile '+str(ordinal[row['id']])
 return data

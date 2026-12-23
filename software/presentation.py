"""Display-only source and terminology annotations, independent of the frozen engine."""
from pathlib import Path
import json

def enrich_model(model):
 data=json.loads(Path(__file__).with_name('presentation_metadata.json').read_text())
 for row in model.metadata:
  pid=row['id'];source=data['sources'].get(row['source_family'],{});ctx=data['contexts'].get(pid,{})
  row.update(species_display=data['species'].get(row['species'],{}).get('label','Organism not yet labelled'),context_display=ctx.get('label','Context not specified'),source_display=source.get('short_citation') or source.get('name',row['source_family']),perturbation_display=data['perturbations'].get(pid,{}).get('label',row['perturbation']),article_title=source.get('title',''),source_citation=source.get('short_citation',''),source_links=source.get('urls',[]),source_accessions=source.get('accessions',[]))
 return data

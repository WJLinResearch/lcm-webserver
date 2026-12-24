"""Input-only diagnostics using frozen annotation/eligibility rules; no scoring changes."""
import collections
import numpy as np
import pandas as pd
from flask import request,jsonify
from lcm_v1.core import pc
from name_harmonization import normalize_name,clear_name_cache

def register_upload_design(app,model):
 @app.post('/api/input-preflight')
 def preflight():
  body=request.get_json();opts=body.get('options',{});df=pc.old.engine.read_csv_input(body.get('csv',''));mode=opts.get('input_mode','log2FC')
  if not 1<=len(df)<=10000:raise ValueError('Input must contain 1–10000 lipid rows')
  column=next((c for c in df if c.lower() in ['lipid','lipid_name']),None)
  if column is None:raise ValueError('Choose the lipid annotation column first')
  if mode=='samples':
   controls=opts.get('controls',[]);treatments=opts.get('treatments',[]);columns=treatments+controls
   if not controls or not treatments:raise ValueError('Assign both sample groups before checking the matrix')
   if len(set(columns))!=len(columns) or any(c not in df for c in columns):raise ValueError('Sample groups must uniquely match matrix columns')
  elif mode in ['log2FC','ratio']:
   columns=['log2FC' if mode=='log2FC' else 'fold_change']
   if columns[0] not in df:raise ValueError('The selected response column is missing')
  else:raise ValueError('Choose sample matrix, log2 fold changes or fold-change ratios')
  rows=[];groups=collections.defaultdict(list)
  for i,row in df.iterrows():
   name=str(row[column]).strip();named=normalize_name(name);a=named['annotation'];values=pd.to_numeric(row[columns],errors='coerce').to_numpy(float);reason=''
   if a is None:reason=named['parser_note']
   elif not np.isfinite(values).all():reason='Missing/non-numeric/non-finite values; excluded by the frozen input rules'
   elif mode!='log2FC' and not (values>0).all():reason='Nonpositive quantities/ratios; no pseudocount applied'
   record=dict(input_row=int(i)+2,original=name,parent=a['key'] if a else None,molecular=a.get('mol') if a else None,name_status=named['name_status'],canonical=named.get('canonical'),name_note=named['parser_note'],status='excluded' if reason else 'input eligible',reason=reason)
   rows.append(record)
   if not reason:groups[a['key']].append(record)
  conflicts=[]
  for parent,items in groups.items():
   mols=[x['molecular'] for x in items]
   if len(items)>1 and (mode!='samples' or any(x in ['',None] for x in mols) or len(set(mols))!=len(mols)):
    conflicts.append(dict(parent=parent,input_rows=[x['input_row'] for x in items],reason='Overlapping or unresolved measurement pools under the frozen parser; no automatic summation'))
  keys={x['parent'] for x in conflicts}
  for row in rows:
   if row['parent'] in keys:row.update(conflicting_pool=True)
  name_counts=dict(collections.Counter(x['name_status'] for x in rows));clear_name_cache()
  return jsonify(name_counts=name_counts,parser='pygoslin 2.2.5 + frozen RC3 representation',normalization_applied=False,rows=rows,conflicts=conflicts,input_rows=len(rows),eligible_before_pool_check=sum(x['status']=='input eligible' for x in rows),rows_in_conflicting_pools=sum(bool(x.get('conflicting_pool')) for x in rows),policy='Optional removal excludes every row in a conflicting pool, without ranking-based selection or imputation. Original input is unchanged until explicitly selected.',scientific_engine_unchanged=True)

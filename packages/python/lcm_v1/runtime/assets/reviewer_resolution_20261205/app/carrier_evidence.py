"""Carrier-normalized explicit-chain evidence; no global score or target label."""
import numpy as np
from biochemical_views import effect,good
VALID={'molar_quantity','molar_composition','species_specific_normalization:verified_class_molar_fraction'}
def values(o,keys=None):
 if o.get('summary_only') or o.get('quantification') not in VALID:return []
 mols={k:np.asarray(v) for k,v in o.get('mols',{}).items() if (keys is None or k in keys) and good(v)};rows=[]
 classes=sorted({o['mol_meta'][k]['cls'] for k in mols})
 for c in classes:
  mm={k:v for k,v in mols.items() if o['mol_meta'][k]['cls']==c}
  if len(mm)<2:continue
  chains={}
  for k,v in mm.items():
   for a in o['mol_meta'][k]['acyl']:chains[tuple(a)]=chains.get(tuple(a),0)+v
  den=sum(chains.values())
  for a,v in sorted(chains.items()):rows.append(dict(lipid_class=c,feature=str(a[0])+':'+str(a[1]),response=effect(v/den,o),molecular_support=len(mm),pool='supported explicit molecular subset within carrier;not whole-cell acyl abundance'))
 return rows
def paired(q,r,pid):
 keys=set(q.get('mols',{}))&set(r.get('mols',{}));a=values(q,keys);b={(z['lipid_class'],z['feature']):z for z in values(r,keys)};out=[]
 for z in a:
  y=b.get((z['lipid_class'],z['feature']))
  if y:out.append(dict(reference_id=pid,lipid_class=z['lipid_class'],feature=z['feature'],query_response=z['response'],reference_response=y['response'],shared_molecular=z['molecular_support'],same_direction=bool(z['response']*y['response']>0),estimand='same exact measured molecular subset;carrier-normalized acyl fraction;no double-bond position or flux inference'))
 return out

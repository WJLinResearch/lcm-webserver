"""Pair-specific reconstruction; historical extractors and definitions unchanged."""
from mlc_common import *
from collections import Counter
PANEL_REGISTRY={}
def panel_id(kind,keys):
    keys=tuple(sorted(keys));h=hashlib.sha256(json.dumps([kind,keys],sort_keys=True).encode()).hexdigest()[:20];PANEL_REGISTRY[h]=dict(panel_id=h,kind=kind,entities=keys,entity_count=len(keys));return h
def scale(o):
    unit=str(o.get('unit','')).lower().replace(' ','');quant=o.get('quantification','')
    if o.get('summary_only'):return ('summary',quant)
    if quant.startswith('species_specific_normalization'):return ('species_normalized','unavailable_baseline_weights')
    if quant=='molar_quantity':
        denom='protein' if 'protein' in unit else 'DNA' if 'dna' in unit else 'dry_tissue' if 'dry' in unit else 'tissue_unspecified' if 'tissue' in unit else 'other:'+unit
        return ('molar_amount',denom)
    if quant=='molar_composition' or 'mol%' in unit:return ('molar_composition','measured_total')
    return ('relative_proxy',quant)
def abundance_compatible(q,r):return scale(q)==scale(r) and scale(q)[0]=='molar_amount'
def both_molar(q,r):return all(scale(o)[0] in ['molar_amount','molar_composition'] for o in [q,r])
def parent_subset(o,keys):
    z=dict(o);z.update(parents={},mols={},mol_meta={},class_quantities={},partial_acyl_quantities={},measurement_quantities={})
    if o.get('summary_only'):z['summary']={k:o['summary'][k] for k in keys};return z
    z['parents']={k:o['parents'][k] for k in keys}
    return z
def mol_subset(o,keys):
    z=dict(o);z.update(parents={},mols={k:o['mols'][k] for k in keys},mol_meta={k:o['mol_meta'][k] for k in keys},class_quantities={},partial_acyl_quantities={},measurement_quantities={})
    for k in keys:
        a=o['mol_meta'][k];z['parents'][a['key']]=z['parents'].get(a['key'],0)+o['mols'][k]
    return z
def role_pools(o):
    out={};support={}
    if not lcm.pool_ok(o):return out,support
    for k,v in o.get('mols',{}).items():
        a=o['mol_meta'][k]
        if a['cls'] not in ['Cer','SM','HexCer','Hex2Cer']:continue
        for chain,count in Counter(tuple(c) for c in a['acyl']).items():
            key=(a['cls'],chain);out[key]=out.get(key,0)+count*v;support.setdefault(key,[]).append(k)
    for key,v in o.get('partial_acyl_quantities',{}).items():out[key]=out.get(key,0)+v;support.setdefault(key,[]).append('partialNacyl:'+key[0]+'|'+str(key[1]))
    return out,support
class Adapter:
    def __init__(self,objects):self.objects=objects;self.natives=[native(o) for o in objects]
    @functools.lru_cache(maxsize=512)
    def subset(self,index,kind,keys):
        o=self.objects[index];z=parent_subset(o,keys) if kind=='parent' else mol_subset(o,keys);return native(z)
    def inputs(self,i,j):
        q,r=self.objects[i],self.objects[j];qn,rn=self.natives[i],self.natives[j];pk=tuple(sorted(set(qn.get('S1',{}).get('keys',[]))&set(rn.get('S1',{}).get('keys',[]))));mk=tuple(sorted(set(q['mols'])&set(r['mols'])));qp=self.subset(i,'parent',pk);rp=self.subset(j,'parent',pk);qm=self.subset(i,'molecular',mk) if mk else {};rm=self.subset(j,'molecular',mk) if mk else {};partial=[]
        qa,ra=mol_subset(q,mk),mol_subset(r,mk);qpool,qs=role_pools(q);rpool,rs=role_pools(r);strict_carriers={q['mol_meta'][k]['cls'] for k in mk}
        for k in sorted(set(qpool)&set(rpool)):
            if k[0] in strict_carriers:continue
            qa['partial_acyl_quantities'][k]=qpool[k];ra['partial_acyl_quantities'][k]=rpool[k];partial.append(k)
        avq=native(qa) if partial else qm;avr=native(ra) if partial else rm
        info=dict(parent_panel=panel_id('reported_parent_sum_composition',pk),molecular_panel=panel_id('exact_molecular',mk),partial_panel=panel_id('explicit_Nacyl_role_relative',tuple(str(k) for k in partial)),shared_parents=len(pk),shared_molecular=len(mk),shared_Nacyl_roles=len(partial),query_scale='|'.join(scale(q)),reference_scale='|'.join(scale(r)),abundance_compatible=abundance_compatible(q,r),molar_pools_compatible=both_molar(q,r),partial_role_warning='N-acyl roles may span different sphingoid bases;not exact molecular equivalence' if partial else '',isomer_warning='shared reported parent pools may differ in unresolved isomers')
        return qp,rp,qm,rm,avq,avr,info
    def reconstruct(self,i,j,fids=None):
        qp,rp,qm,rm,aq,ar,info=self.inputs(i,j);out={}
        for fid in fids or bc.IDS:
            aa,bb=(aq,ar) if fid[0]=='A' else (qm,rm) if fid[0] in 'FD' or fid=='S2' else (qp,rp)
            out[fid]=compare(aa,bb,fid)
        return out,info
    def score(self,i,j):
        q,r=self.objects[i],self.objects[j];qp,rp,qm,rm,aq,ar,info=self.inputs(i,j);a=qp.get('S1');b=rp.get('S1');global_score=np.nan
        if a and b:
            ka=list(a['keys']);kb=list(b['keys']);assert ka==kb
            if len(ka)>=lcm.MIN['S1']:
                x=a['e'];y=b['e'];global_score=safe_cos(x,y) if info['abundance_compatible'] else safe_cos(x-x.mean(),y-y.mean())
        matched_views=[]
        for group in [['S1'],['C1','C2','C3'],['A1','A2','A3','A4','A5','A6']]:
            vals=[]
            for fid in group:
                aa,bb=(aq,ar) if fid.startswith('A') else (qp,rp);vals.append(compare(aa,bb,fid)[0])
            matched_views.extend(vals)
        # Same raw M1 biological families as a diagnostic, with no quantification gating.
        # For class evidence prefer genuinely matched molecular quantities.
        cx,cy=(qm,rm) if info['shared_molecular'] else (qp,rp);class_score=np.nan;class_fid=''
        if info['abundance_compatible']:
            vals=[compare(cx,cy,f)[0] for f in ['C1','C2','C3']];class_score=ev.safe_mean(np.array(vals));class_fid='C1/C2/C3_matched'
        elif info['molar_pools_compatible']:
            class_score=compare(cx,cy,'C2')[0];class_fid='C2_relative_molar'
        if not np.isfinite(class_score):
            class_score=compare(qp,rp,'P_Cratio')[0];class_fid='P_Cratio_matched_summary_proxy'
        if not np.isfinite(class_score):
            ca=qp.get('P_Cmean');cb=rp.get('P_Cmean')
            if ca and cb and len(ca['keys'])==len(cb['keys']) and tuple(ca['keys'])==tuple(cb['keys']) and len(ca['keys'])>=lcm.MIN['P_Cmean']:class_score=safe_cos(ca['e']-ca['e'].mean(),cb['e']-cb['e'].mean());class_fid='centered_P_Cmean_proxy'
        acyl_fids=['A2','A3','A4','A5','A6']
        if info['abundance_compatible'] and not info['shared_Nacyl_roles']:acyl_fids=['A1']+acyl_fids
        acyl_score=ev.safe_mean(np.array([compare(aq,ar,f)[0] for f in acyl_fids]));info['class_evidence']=class_fid;info['global_route']='compatible_abundance' if info['abundance_compatible'] else 'relative_common_panel_Pearson';info['acyl_evidence']=';'.join(acyl_fids)
        return np.array([global_score,class_score,acyl_score]),np.array(matched_views),info

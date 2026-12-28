"""One authority for measurement scale, aggregation, direction and cache identity.

Annotation is an injected, version-pinned parser. Original labels/rows and the
direct-versus-derived parent origin survive conversion and subsequent cleaning.
"""
from collections import defaultdict
import hashlib,json,re
import numpy as np

VERSION='LCM-source-contract-observed60-1-observed-sum-1'
from .observed_sum import observed_sum,member_coverage
from .observed_math import coverage, quantity_coverage, estimate
WITHIN_CLASS={'species_specific_normalization:within_class_mol_composition','species_specific_normalization:verified_class_molar_fraction'}
MOLAR={'molar_quantity','molar_composition'}

def unique_metadata_rows(rows,id_key,design_keys):
    """One physical sample cannot become two replicates through ISA repetition."""
    by={}
    for row in rows:
        key=str(row[id_key]);signature=tuple(str(row.get(k,'')) for k in design_keys)
        if key in by and by[key][0]!=signature:raise ValueError('Conflicting metadata for physical sample: '+key)
        by.setdefault(key,(signature,row))
    return [r for signature,r in by.values()]

def validate_sample_mapping(treated,controls,factors=None,match_fields=(),paired=False):
    if not treated or not controls:raise ValueError('Missing experimental/control arm')
    if len(set(treated))!=len(treated) or len(set(controls))!=len(controls):raise ValueError('Duplicate sample IDs within arm')
    if not paired and set(treated)&set(controls):raise ValueError('Same physical sample in both arms')
    f=factors or {}
    for sample in treated+controls:
        role=str(f.get(sample,{}).get('sample_role','')).lower()
        if role in ['qc','blank','pooled qc','quality control']:raise ValueError('QC/blank sample included in experimental contrast')
    for key in match_fields:
        q={str(f[s].get(key,'')) for s in treated};c={str(f[s].get(key,'')) for s in controls}
        if '' in q|c or q!=c:raise ValueError('Unmatched design stratum: '+key)
    return True

def declared_scale(unit, default='relative_intensity_proxy'):
    """Read a declared quantitative unit, never infer it from file extension."""
    u=str(unit).strip().replace('μ','u').replace('µ','u').lower()
    if re.search(r'within[ -]?class|class[ -]?(?:molar|mol%)',u) and ('mol' in u or 'fraction' in u):return 'species_specific_normalization:within_class_mol_composition'
    if 'mol%' in u or 'mol %' in u:return 'molar_composition'
    if re.match(r'^(?:[fpnum]?mol\b|[fpnum]m\b)',u):return 'molar_quantity'
    if re.match(r'^(?:[pnum]?g)[ /]',u):return 'mass_quantity_source_only'
    return default

def concentration_values(values,source_unit,target_unit):
    """Only dimensionally established concentration conversions, no new normalization."""
    units={'M':1.,'mM':1e-3,'uM':1e-6,'μM':1e-6,'µM':1e-6,'nM':1e-9,'pM':1e-12,'nmol/ml':1e-6,'pmol/ml':1e-9}
    if source_unit not in units or target_unit not in units:raise ValueError('Unregistered concentration conversion')
    return np.asarray(values,float)*(units[source_unit]/units[target_unit])

def permissions(scale,evidence=None):
    e=evidence or {}
    return dict(same_parent=scale in MOLAR|WITHIN_CLASS or bool(e.get('verified_same_parent_amounts')),
                across_classes=scale in MOLAR or bool(e.get('verified_semquant_pooling')),
                percentage=scale in MOLAR or bool(e.get('verified_semquant_percentage')))

def build_measurements(names,values,treated,controls,annotate,scale,unit='',evidence=None,input_scale='linear',paired=False,batch_q=None,batch_c=None):
    a=np.asarray(values,float)
    if a.shape!=(len(names),len(treated)+len(controls)):raise ValueError('Feature/sample matrix shape mismatch')
    if len(set(treated))!=len(treated) or len(set(controls))!=len(controls):raise ValueError('Duplicate sample IDs within an arm')
    if input_scale not in ['linear','log2']:raise ValueError('Unverified input transformation')
    context=dict(nq=len(treated),nc=len(controls),paired=paired,qn=list(treated),cn=list(controls),_missing_value_policy='observed60')
    if batch_q is not None:context.update(batch_q=list(batch_q),batch_c=list(batch_c))
    usable=np.isfinite(a)&((a>0) if input_scale=='linear' else True)
    a=np.where(usable,a,np.nan)
    anns=[annotate(str(n)) for n in names];valid=coverage(a.T,context);pg=defaultdict(list);mg=defaultdict(list);trace=[]
    for i,(name,ann) in enumerate(zip(names,anns)):
        trace.append(dict(original_row=i+2,original_name=str(name),parent=(ann.get('_quantity_parent_key') or ann['key']) if ann else '',molecular_parent=ann['key'] if ann else '',molecular=ann.get('mol') if ann else '',finite_positive=bool(usable[i].all()),parent_retained=False,molecular_retained=False,reason='unrecognized identity' if not ann else 'below groupwise 60 percent observed coverage; no imputation' if not valid[i] else 'not retained'))
        if ann and valid[i]:
            pg[ann.get('_quantity_parent_key') or ann['key']].append(i)
            if ann.get('mol'):mg[ann['mol']].append(i)
    parents={};mols={};meta={};origin={};perm=permissions(scale,evidence)
    if input_scale=='log2':perm['same_parent']=False
    for key,ix in mg.items():
        if len(ix)!=1:
            for i in ix:trace[i]['reason']='duplicate molecular identity; unresolved channel'
            continue
        i=ix[0];mols[key]=a[i].copy();meta[key]=anns[i];trace[i]['molecular_retained']=True
    for key,ix in pg.items():
        direct=[i for i in ix if not anns[i].get('mol') and not anns[i].get('_quantity_identity')]
        if direct:
            if len(direct)>1 and any(not np.array_equal(a[direct[0]],a[j],equal_nan=True) for j in direct[1:]):
                for i in direct:trace[i]['reason']='conflicting direct parent rows; unresolved'
                continue
            i=direct[0];parents[key]=a[i].copy();origin[key]=dict(kind='direct',source_rows=[j+2 for j in direct],scope='within-feature response; children not added',contract=VERSION)
            for j in direct:trace[j].update(parent_retained=True,reason='unique direct parent quantity; no child addition')
            continue
        mids=[anns[i].get('mol') or anns[i].get('_quantity_identity') for i in ix]
        if len(ix)==1:
            i=ix[0];parents[key]=a[i].copy();origin[key]=dict(kind='single_molecular',source_rows=[i+2],scope='one measured constituent',contract=VERSION);trace[i].update(parent_retained=True,reason='single measured molecular constituent')
        elif perm['same_parent'] and len(set(mids))==len(ix) and all(mids) and not any(anns[i].get('_quantity_identity','').startswith('overlapping_channel:') for i in ix):
            # Every member already has an explicit, identical canonical parent.
            parents[key]=observed_sum(a[ix],axis=0);origin[key]=dict(member_coverage=member_coverage(a[ix],context,[str(i+2) for i in ix]),kind='verified_same_parent_sum',source_rows=[i+2 for i in ix],scope='same class/parent only' if scale in WITHIN_CLASS else 'source-supported additive quantities',contract=VERSION)
            for i in ix:trace[i].update(parent_retained=True,reason='verified same-parent quantity sum before logarithm')
        else:
            for i in ix:trace[i]['reason']='molecular response retained; no justified parent quantity sum'
    for key in list(parents):
        if not coverage(np.asarray(parents[key])[:,None],context)[0]:
            for row in origin[key]['source_rows']:
                trace[row-2].update(parent_retained=False,reason='Fixed parent pool below groupwise 60 percent coverage')
            del parents[key];del origin[key]
    for i,tr in enumerate(trace):
        tr.update(valid_treatment=int(usable[i,:len(treated)].sum()),valid_control=int(usable[i,len(treated):].sum()),n_treatment=len(treated),n_control=len(controls),observed_coverage_pass=bool(valid[i]))
    out=dict(parents=parents,mols=mols,mol_meta=meta,_parent_provenance=origin,_quantity_evidence=dict(evidence or {}),quantification=scale,unit=unit,nq=len(treated),nc=len(controls),qn=list(treated),cn=list(controls),_conversion_contract=VERSION,_missing_value_policy='observed60',_input_scale=input_scale)
    out.update(paired=paired)
    if batch_q is not None:out.update(batch_q=list(batch_q),batch_c=list(batch_c))
    if input_scale=='log2':out.update(parents={},mols={},log_values=parents,molecular_log_values=mols)
    return out,trace

def prepare_effects(names,values,annotations,exclusions=None):
    """One duplicate contract for source summaries and uploads; never add effects.

    Distinct molecular effects may survive an unresolved species parent pool.
    Repeated molecular identities remain excluded as unresolved measurements.
    """
    if not (len(names)==len(values)==len(annotations)):raise ValueError('Effect preparation shape mismatch')
    exclusions=exclusions or ['']*len(names)
    if len(exclusions)!=len(names):raise ValueError('Effect exclusion shape mismatch')
    parents=defaultdict(list);molecular=defaultdict(list);trace=[]
    for i,(name,value,ann,mask) in enumerate(zip(names,values,annotations,exclusions)):
        good=bool(ann and np.isfinite(value) and not mask)
        tr=dict(original_row=i+2,original_name=name,parent=ann['key'] if ann else '',molecular=ann.get('mol') if ann else '',parent_retained=False,molecular_retained=False,
                reason=mask or ('unrecognized identity' if not ann else 'nonfinite published effect' if not np.isfinite(value) else 'pending duplicate check'))
        trace.append(tr)
        if good:
            parents[ann['key']].append(i)
            if ann.get('mol'):molecular[ann['mol']].append(i)
    summary={};summary_molecular={}
    for key,ix in parents.items():
        if len(ix)==1:
            i=ix[0];summary[key]=float(values[i]);trace[i].update(parent_retained=True,reason='Published effect; no sample quantities inferred')
        else:
            for i in ix:trace[i]['reason']='Duplicate effect identity; effects cannot be added or averaged'
    for key,ix in molecular.items():
        if len(ix)==1:
            i=ix[0];summary_molecular[key]=float(values[i]);trace[i]['molecular_retained']=True
            if not trace[i]['parent_retained']:trace[i]['reason']='Distinct molecular effect retained; parent effect not reconstructed'
        else:
            for i in ix:trace[i]['reason']='Duplicate molecular effect; unresolved channel'
    summary_annotations={}
    for i,ann in enumerate(annotations):
        if ann and trace[i]['parent_retained']:summary_annotations[ann['key']]=ann
        if ann and trace[i]['molecular_retained']:summary_annotations[ann['mol']]=ann
    q=dict(parents={},mols={},mol_meta={},summary=summary,summary_molecular=summary_molecular,summary_annotations=summary_annotations,
           summary_only=True,nq=None,nc=None,qn=[],cn=[],paired=False,quantification='summary_transformed_response',unit='log2FC',_conversion_contract=VERSION)
    return q,trace

def attach_lower_resolution(q,names,values,canonical,trace,exclusions=None,input_scale='linear'):
    """Separate class totals and source-bound partial bins; never create species.

    Ambiguous bare SM16:0 is not automatically treated as a class-total row.
    Only exact registered class totals and evidence-bound source bins qualify.
    """
    if input_scale!='linear':return q,trace
    masks=exclusions or ['']*len(names);v=np.asarray(values,float)
    values=np.where(np.isfinite(v)&(v>0),v,np.nan)
    valid=coverage(values.T,q);groups=defaultdict(list);partial=defaultdict(list)
    for i,(a,mask) in enumerate(zip(canonical,masks)):
        if mask or not valid[i]:continue
        if a['reason_code']=='REGISTERED_CLASS_ONLY_NO_STRUCTURE':groups[a['lipid_class']].append(('direct',i))
        elif a.get('partial_source_annotation') or a.get('source_class_bin_annotation'):
            groups[a['lipid_class']].append(('source_bin',i))
            if a['eligibility_by_fingerprint']['individual_acyl_chains']:
                for acyl in a['acyl_coordinates']:partial[(a['lipid_class'],tuple(acyl))].append(i)
    q['class_quantities']={};q['partial_acyl_quantities']={};q['_lower_resolution_provenance']={}
    permitted=permissions(q['quantification'],q.get('_quantity_evidence'))['same_parent']
    for cls,items in groups.items():
        direct=[i for kind,i in items if kind=='direct']
        indices=direct if direct else [i for _,i in items]
        if direct and len(direct)!=1:
            for i in direct:trace[i]['reason']='Multiple direct class totals; unresolved measurement channels'
            continue
        if not direct and (not permitted or len({names[i] for i in indices})!=len(indices)):continue
        total=observed_sum(values[indices],axis=0)
        if not quantity_coverage(total,q)[0]:continue
        q['class_quantities'][cls]=total
        q['_lower_resolution_provenance'][cls]=dict(member_coverage=member_coverage(values[indices],q,[str(i+2) for i in indices]),kind='direct_class_total' if direct else 'source_verified_disjoint_class_bins',source_rows=[i+2 for i in indices],species_created=False)
        for i in indices:trace[i].update(class_retained=True,reason='Explicit class quantity retained without creating species')
    for key,indices in partial.items():
        if len(indices)!=1:continue
        i=indices[0]
        q['partial_acyl_quantities'][key]=values[i]
        trace[i].update(chain_retained=True,reason='Source-explicit N-acyl quantity retained; LCB and species remain unknown')
    q['measurement_quantities']={names[i]:values[i] for i,tr in enumerate(trace) if tr.get('class_retained') or tr.get('chain_retained')}
    return q,trace

def clean_measurements(profile):
    o=dict(profile);drops=[]
    for field in ['parents','mols']:
        good={}
        for key,v in o.get(field,{}).items():
            x=np.asarray(v,float)
            if x.ndim==1 and quantity_coverage(x,o)[0]:good[key]=np.where(np.isfinite(x)&(x>0),x,np.nan)
            else:drops.append((field,key,'nonpositive/missing; no imputation'))
        o[field]=good
    by=defaultdict(list)
    for key,a in o.get('mol_meta',{}).items():
        if key in o['mols']:by[a['key']].append(key)
    for key,keys in by.items():
        if len(keys)<2 or key not in o['parents']:continue
        proof=o.get('_parent_provenance',{}).get(key,{})
        if proof.get('kind')=='direct':continue
        e=dict(o.get('_quantity_evidence',{}))
        if o.get('_verified_semquant_pooling'):e['verified_same_parent_amounts']=True
        if permissions(o.get('quantification'),e)['same_parent']:
            if proof.get('kind') in ['verified_same_parent_sum','single_molecular']:continue
        if key in o['parents'] and not proof:
            # Legacy aggregates without provenance must be rebuilt, not guessed.
            del o['parents'][key];drops.append(('parents',key,'legacy pooled quantity lacks source-row provenance; rebuild required'))
    o['mol_meta']={k:v for k,v in o.get('mol_meta',{}).items() if k in o['mols']}
    return o,drops

def response(values,n_treated,scale='linear',paired=False,batches=None):
    x=np.asarray(values,float)
    if scale=='published_log2FC':return x.copy()
    if scale=='published_FC':
        if np.any(x<=0):raise ValueError('Nonpositive published ratio')
        return np.log2(x)
    if scale not in ['linear','log2']:raise ValueError('Unknown response scale')
    if scale=='linear':
        if not np.isfinite(x).all() or np.any(x<=0):raise ValueError('Invalid sample quantity; no zero filling')
        x=np.log2(x)
    if batches is not None:
        q,c=batches;levels=sorted(set(q)|set(c));return np.mean([x[:n_treated][np.array(q)==b].mean(0)-x[n_treated:][np.array(c)==b].mean(0) for b in levels],0)
    return x[:n_treated].mean(0)-x[n_treated:].mean(0)

def published_effects(effects,scale='published_log2FC'):
    """An effect-only assay never inherits another assay's sample identities."""
    if scale not in ['published_log2FC','published_FC']:raise ValueError('Unverified published effect scale')
    keys=list(effects);v=np.asarray([effects[k] for k in keys],float)
    if not np.isfinite(v).all():raise ValueError('Nonfinite author effect')
    out=response(v,0,scale)
    return dict(summary=dict(zip(keys,map(float,out))),summary_only=True,parents={},mols={},mol_meta={},nq=None,nc=None,qn=[],cn=[],paired=False)

def cache_identity(profile,configuration,method_hash):
    def enc(v):
        if isinstance(v,np.ndarray):return v.tolist()
        if isinstance(v,np.generic):return stable(v.item())
        if isinstance(v,float) and not np.isfinite(v):return None
        raise TypeError(type(v).__name__)
    fields=['parents','mols','mol_meta','summary','summary_molecular','log_values','molecular_log_values','class_quantities','partial_acyl_quantities','measurement_quantities','nq','nc','qn','cn','paired','summary_only','batch_q','batch_c','quantification','unit','_parent_provenance','_quantity_evidence','_quantity_parent_aliases','_verified_semquant_pooling','_verified_semquant_percentage']
    def stable(v):
        if isinstance(v,dict):return [[stable(k),stable(w)] for k,w in sorted(v.items(),key=lambda z:repr(z[0]))]
        if isinstance(v,(list,tuple)):return [stable(w) for w in v]
        if isinstance(v,np.ndarray):return stable(v.tolist())
        if isinstance(v,np.generic):return v.item()
        return v
    payload=dict(profile=stable({k:profile[k] for k in fields if k in profile}),configuration=configuration,method_hash=method_hash,contract=VERSION)
    return hashlib.sha256(json.dumps(payload,sort_keys=True,separators=(',',':'),default=enc,allow_nan=False).encode()).hexdigest()

"""One observed60 input adapter used by package, API and web adapters."""
import numpy as np
import pandas as pd
import csv,io
from .expanded_names import annotate
from .canonical_annotations import parse_lipid_name,legacy_projection,annotation_hash,CONTRACT_VERSION,register_annotation_properties
from .measurement_contract import build_measurements,prepare_effects,attach_lower_resolution
from .source_policies import quantity_policy

def read_csv_input(content):
    text=content.decode('utf-8-sig') if isinstance(content,bytes) else content.lstrip('\ufeff')
    header=[x.strip() for x in next(csv.reader(io.StringIO(text)),[])]
    if not header or len(header)!=len(set(header)):raise ValueError('Duplicate or empty CSV header')
    frame=pd.read_csv(io.StringIO(text),keep_default_na=False,float_precision='round_trip')
    frame.columns=header
    return frame

def parse_uploaded(df,opts,canonical_annotations=None):
    df=df.copy();df.columns=[str(c).strip() for c in df.columns]
    if not df.columns.is_unique:raise ValueError('Duplicate input column names')
    mode={'matrix':'samples'}.get(opts.get('mode','log2FC'),opts.get('mode','log2FC'))
    if mode not in ('samples','quantities','log2FC'):raise ValueError('Unsupported input format')
    lc=next((c for c in df if c.lower() in ('lipid','lipid_name')),None)
    if lc is None:raise ValueError('A lipid column is required')
    limit=opts.get('_trusted_source_row_limit',20000)
    if not 1<=len(df)<=limit:raise ValueError('Input exceeds the declared row limit')
    names=df[lc].astype(str).tolist()
    canonical=canonical_annotations if canonical_annotations is not None else [parse_lipid_name(n,opts.get('explicit_context')) for n in names]
    if len(canonical)!=len(names) or any(a['original_name']!=n for a,n in zip(canonical,names)):raise ValueError('Prepared annotation/input binding mismatch')
    for a in canonical:register_annotation_properties(a)
    anns=[legacy_projection(a) for a in canonical]
    prepared={n:a for n,a in zip(names,anns)}
    cc=opts.get('controls') or [];tt=opts.get('treatments') or []
    if isinstance(cc,str):cc=[s.strip() for s in cc.split(',') if s.strip()]
    if isinstance(tt,str):tt=[s.strip() for s in tt.split(',') if s.strip()]
    if mode=='quantities':cc=['control'];tt=['treatment']
    mapping=[]
    if mode=='log2FC':
        fc=next((c for c in df if c.lower()=='log2fc'),None)
        if fc is None:raise ValueError('A log2FC column is required')
        values=pd.to_numeric(df[fc],errors='coerce').to_numpy(float)
        q,trace=prepare_effects(names,values,anns,opts.get('_source_exclusions'))
        for position,(name,a,tr) in enumerate(zip(names,anns,trace)):
            valid=tr['parent_retained'] or tr['molecular_retained']
            mapping.append(dict(input_row=position+2,original=name,parent=a['key'] if a else None,
                                molecular=a.get('mol') if a else None,status='retained' if valid else 'excluded',
                                parent_retained=tr['parent_retained'],molecular_retained=tr['molecular_retained'],reason=tr['reason']))
    else:
        if not cc or not tt or any(c not in df for c in tt+cc):raise ValueError('Both sample groups must match input columns')
        if len(set(cc))!=len(cc) or len(set(tt))!=len(tt) or set(cc)&set(tt):raise ValueError('Each sample must occur exactly once in one group')
        values=df[tt+cc].apply(pd.to_numeric,errors='coerce').to_numpy(float,copy=True)
        exclusions=opts.get('_source_exclusions') or ['']*len(names)
        if len(exclusions)!=len(names):raise ValueError('Source exclusion count mismatch')
        for i,mask in enumerate(exclusions):
            if mask:values[i]=np.nan
        scale,evidence=quantity_policy((opts.get('explicit_context') or {}).get('source_id'),opts.get('quantification','relative_intensity_proxy'),opts.get('unit','source-defined'),opts.get('quantity_evidence'))
        q,trace=build_measurements(names,values,tt,cc,lambda n:prepared[n],scale,
                                   opts.get('unit','source-defined'),evidence,
                                   input_scale=opts.get('input_scale','linear'),paired=bool(opts.get('paired')),batch_q=opts.get('batch_q'),batch_c=opts.get('batch_c'))
        q,trace=attach_lower_resolution(q,names,values,canonical,trace,exclusions,opts.get('input_scale','linear'))
        q.update(summary_only=False)
        for position,(name,a,tr) in enumerate(zip(names,anns,trace)):
            if exclusions[position]:tr['reason']=exclusions[position]
            retained=bool(tr['parent_retained'] or tr['molecular_retained'] or tr.get('class_retained') or tr.get('chain_retained'))
            mapping.append(dict(input_row=position+2,original=name,parent=a['key'] if a else None,
                                molecular=a.get('mol') if a else None,status='retained' if retained else 'excluded',
                                parent_retained=tr['parent_retained'],molecular_retained=tr['molecular_retained'],class_retained=tr.get('class_retained',False),chain_retained=tr.get('chain_retained',False),reason=tr['reason'],valid_treatment=tr['valid_treatment'],valid_control=tr['valid_control'],
                                treatment_samples=len(tt),control_samples=len(cc)))
    for row,ann in zip(mapping,canonical):
        row.update(canonical_annotation=ann,canonical=ann['canonical_identity'],lipid_class=ann['lipid_class'],structural_resolution=ann['structural_resolution'],name_status=ann['parsing_status'],reason_code=ann['reason_code'],annotation_hash=annotation_hash(ann),eligibility_by_fingerprint=ann['eligibility_by_fingerprint'])
    role=opts.get('analysis_role','sample_level')
    if role not in ('sample_level','effect_only_from_source_samples'):raise ValueError('Unknown analysis evidence role')
    if role=='effect_only_from_source_samples' and not q.get('summary_only'):
        from ..core import make_view
        sv=make_view(q,'S1');mv=make_view(q,'S2')
        q=dict(q,summary=dict(zip(sv['keys'],map(float,sv['e']))) if sv else {},summary_molecular=dict(zip(mv['keys'],map(float,mv['e']))) if mv else {},
                 parents={},mols={},mol_meta={},summary_only=True)
    q['_analysis_evidence_role']=role
    if not any(x['status']=='retained' for x in mapping) and not opts.get('_allow_empty_preparation'):raise ValueError('No resolved lipid rows meet the observed-value requirements')
    q.update(id=opts.get('query_id','uploaded'),source=opts.get('query_source','uploaded'),
             target='unknown',context='User-supplied comparison',ptype='unknown',
             _missing_value_policy='observed60')
    q['canonical_annotations']=canonical
    q['_preparation_contract']=CONTRACT_VERSION
    q['input_audit']=dict(input_rows=len(df),retained_rows=sum(x['status']=='retained' for x in mapping),
                         excluded_rows=sum(x['status']=='excluded' for x in mapping),
                         mode=mode,control_samples=cc,treatment_samples=tt,
                         minimum_valid_fraction_per_group=.6,no_imputation=True,
                         response='Mean log2 of observed positive treatment values minus control values',
                         coverage_does_not_establish_QC=True)
    return q,pd.DataFrame(mapping)

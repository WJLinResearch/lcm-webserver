"""Goslin-only annotation with explicit, evidence-bound acceptance.

No legacy structure parser or network parser is used. Syntax and experimental
resolution are separate. All coordinates consumed by the original numerical
engine are projections of this contract, never another parse implementation.
"""
import copy,csv,hashlib,importlib.metadata,json,math,re,threading,unicodedata
from functools import lru_cache
from pathlib import Path
from pygoslin.parser.Parser import LipidParser
from pygoslin.domain.LipidLevel import LipidLevel
from pygoslin.domain.LipidClass import all_lipids
from pygoslin.domain.Element import Element
PARSER_VERSION=importlib.metadata.version('pygoslin')
PINNED_VERSION='2.2.5'
if PARSER_VERSION!=PINNED_VERSION:raise RuntimeError('Unaccepted pygoslin version: '+PARSER_VERSION)
CONTRACT_VERSION='LCM-canonical-annotations-2-candidate'
from .taxonomy import VERSION as TAXONOMY_VERSION,classify
SOURCE_MAPPING_VERSION=json.loads(Path(__file__).with_name('source_mapping_registry.json').read_text())['version']
from .nomenclature_normalization import normalize,split_annotations,headgroup,NONLIPIDS,RULES as UNIVERSAL_RULES,VERSION as MAPPING_VERSION
_lock=threading.RLock();_parser=None
CATEGORIES={'GP':'Glycerophospholipids','GL':'Glycerolipids','SP':'Sphingolipids','ST':'Sterol lipids','FA':'Fatty acyls','PR':'Prenol lipids','SL':'Saccharolipids','PK':'Polyketides'}
def safe_normalize(name):
    s,rules,metadata=normalize(name)
    return s,rules

def _db(f):return len(f.double_bonds) if isinstance(f.double_bonds,dict) else int(f.double_bonds)
def _oxygen_string(s):return re.sub(r';O(?=$|/|_)',';O1',s)
def _fg(groups):
    return {k:[dict(name=x.name,count=x.count,position=x.position,stereochemistry=x.stereochemistry,double_bonds=x.double_bonds,children=_fg(x.functional_groups)) for x in v] for k,v in groups.items()}
def _text(z,level):
    try:return _oxygen_string(z.get_lipid_string(level))
    except Exception:return None

def _formula(z):
    try:return z.get_sum_formula()
    except Exception:return None

def _projection(z,grammar,input_name):
    hg=z.lipid.headgroup;tax=all_lipids[hg.lipid_class];info=z.lipid.info
    if tax['name']=='UNDEFINED':raise ValueError('Undefined Goslin headgroup is not an accepted lipid identity')
    explicit_ethers=len(re.findall(r'(?:^|[ /_(])(?:O-|P-)',input_name))
    aggregate=re.search(r'\b([dt])O-',input_name)
    if aggregate:explicit_ethers=max(explicit_ethers,{'d':2,'t':3}[aggregate[1]])
    if explicit_ethers and int(info.num_ethers)!=explicit_ethers:raise ValueError('Grammar loses explicitly reported ether linkage')
    species=_text(z,LipidLevel.SPECIES);molecular=_text(z,LipidLevel.MOLECULAR_SPECIES) if info.level.value>=LipidLevel.MOLECULAR_SPECIES.value and z.lipid.fa_list else None
    canonical=_oxygen_string(z.get_lipid_string());level=info.level.name
    # Goslin folds vinyl ether DB into species O- totals. Retain the explicit
    # typed linkage and render its reported non-vinyl DB count in the LCM key.
    if info.num_ethers and info.extended_class.name=='ETHER_PLASMENYL':
        species=species.replace(' O-'+str(info.num_carbon)+':'+str(_db(info)), ' P-'+str(info.num_carbon)+':'+str(_db(info)-int(info.num_ethers)),1)
        if level=='SPECIES':canonical=species
    # Some grammars print an inferred ether position. Unordered input remains
    # molecular composition; never report sn evidence introduced by a grammar.
    if '_' in input_name and level in ('SN_POSITION','STRUCTURE_DEFINED','FULL_STRUCTURE','COMPLETE_STRUCTURE'):
        canonical=molecular or species;level='MOLECULAR_SPECIES'
    taxid=re.search(r'\[([A-Z]{2}\d+)\]',tax['description']);taxid=taxid.group(1) if taxid else None
    cls=tax['name'];subclass=cls
    source_cls,_,_=headgroup(input_name)
    # Shorthand2020 prints GlcCer/GalCer as generic HexCer and decorated
    # gangliosides using composition-only headgroups. Keep the specificity
    # explicitly supplied by the source, never infer a more specific glycan.
    glycan_head=hg.lipid_category.name=='SP' and (any(not d.suffix for d in hg.decorators) or source_cls in ('GlcCer','GalCer','HexCer','Hex2Cer','LacCer','SHexCer','SHex2Cer','HexACer'))
    if glycan_head:
        printed=hg.get_lipid_string(LipidLevel.CLASS)
        glycan_label=source_cls or printed
        for old,new in [(species,'species'),(molecular,'molecular'),(canonical,'canonical')]:
            if old and old.startswith(printed+' '):
                value=glycan_label+old[len(printed):]
                if new=='species':species=value
                elif new=='molecular':molecular=value
                else:canonical=value
        cls=glycan_label;subclass=glycan_label
        exact=next((t for t in all_lipids if t['name']==glycan_label),None)
        match=re.search(r'\[([A-Z]{2}\d+)\]',exact['description']) if exact else None
        taxid=match.group(1) if match else None
    taxonomy=classify(tax,glycan_label if glycan_head else None)
    cls=taxonomy['lipid_class'];subclass=taxonomy['lipid_subclass'];taxid=taxonomy['lipidmaps_class_id']
    # A chain separator reports ordering, not double-bond/OH positions.
    if '/' in input_name and not re.search(r'\d+:\d+\([^)]*\)|;\d+(?:OH|oxo)|;[RS]',input_name) and info.level.value>LipidLevel.SN_POSITION.value:
        level='SN_POSITION'
        canonical=_text(z,LipidLevel.SN_POSITION) or molecular or species
    # In sphingolipids '/' separates the LCB and N-acyl roles. It cannot
    # establish stereospecific glycerol numbering, which applies to GL/GP.
    if hg.lipid_category.name=='SP' and level=='SN_POSITION':
        level='MOLECULAR_SPECIES';canonical=molecular or species
    interchangeable={'PC','PE','PG','PI','PS','PA','DG','TG','MG','CL','LCL','DLCL','BMP','MGDG','DGDG','DGMG','MGMG','SQDG','SMGDG','DGCC','CDPDAG','CPA','PE-NMe','PE-NMe2','MMPE','DMPE','PEt','PGP','PIP','PIP2','PIP3','PMeOH','PnE','Glc-GP'}
    if tax['name'] in interchangeable and molecular and '_' in molecular:
        # Sort only Goslin-rendered interchangeable chain descriptors at the
        # coarser molecular-composition layer. LCB/N-acyl, wax-ester roles and
        # source sn/DB/OH positions are not exchanged or inferred.
        head,tail=molecular.split(' ',1)
        molecular=head+' '+'_'.join(sorted(tail.split('_')))
        if level=='MOLECULAR_SPECIES':canonical=molecular
    chains=[]
    if info.level.value>=LipidLevel.MOLECULAR_SPECIES.value:
        for f in z.lipid.fa_list:
            if f.num_carbon<=0:continue
            bond=f.lipid_FA_bond_type.name
            role='long_chain_base' if bond.startswith('LCB') else 'N_acyl' if hg.lipid_category.name=='SP' else 'alkyl' if 'ETHER' in bond else 'acyl'
            chains.append(dict(role=role,carbon=int(f.num_carbon),double_bonds=_db(f),bond_type=bond,position='unknown' if level=='MOLECULAR_SPECIES' or hg.lipid_category.name=='SP' else f.position,modifiers=_fg(f.functional_groups)))
    decorator_acyl=[f for d in hg.decorators for f in d.functional_groups.get('decorator_acyl',[])]
    if info.level.value>=LipidLevel.MOLECULAR_SPECIES.value:
        for f in decorator_acyl:
            chains.append(dict(role='O_acyl',carbon=int(f.num_carbon),double_bonds=_db(f),bond_type=f.lipid_FA_bond_type.name,position='unknown',modifiers=_fg(f.functional_groups)))
    # Existing acyl coordinates represent unmodified ester/N-acyl chains only.
    # LCB/alkyl/modified chains stay in the contract, never in fatty-acyl pools.
    valid=[c for c in chains if c['role'] in ('acyl','N_acyl','O_acyl') and c['bond_type']=='ESTER' and not c['modifiers']]
    all_acyl=bool(chains) and len(valid)==sum(c['role']!='long_chain_base' for c in chains) and bool(valid)
    glycan=glycan_label if glycan_head else 'unknown'
    oxygen=_fg(info.functional_groups)
    ethers=[dict(role=c['role'],bond_type=c['bond_type'],position=c['position']) for c in chains if 'ETHER' in c['bond_type']]
    if info.num_ethers and not ethers:ethers=[dict(bond_type=info.extended_class.name,count=info.num_ethers,position='unknown')]
    # Rendered species includes decorator acyls and LCB-linked oxygens omitted
    # from LipidSpeciesInfo's internal FA-only elemental count. Read only the
    # Goslin-produced species suffix; this is an output adapter, not a parser.
    rendered_oxygen=re.search(r';O(\d*)$',species or '')
    species_oxygen=int(rendered_oxygen[1] or 1) if rendered_oxygen else max(0,int(info.get_elements().get(Element.O,0)))
    total_carbon=int(info.num_carbon)+sum(int(f.num_carbon) for f in decorator_acyl)
    total_db=_db(info)+sum(_db(f) for f in decorator_acyl)
    return dict(canonical_identity=canonical,lipid_category=CATEGORIES.get(hg.lipid_category.name,hg.lipid_category.name),lipid_class=cls,lipid_subclass=subclass,functional_class='unknown',lipidmaps_class_id=taxid,lipid_main_class_id=taxonomy['lipid_main_class_id'],analysis_class_id=taxonomy['analysis_class_id'],species_key=species,molecular_key=molecular,structural_resolution=level,chain_roles=chains,ether_modifiers=ethers,oxygen_modifiers=oxygen,glycan_identity=glycan,parser_grammar=grammar,
                eligibility_by_fingerprint=dict(lipid_class=True,species=bool(species) and info.level.value>=LipidLevel.SPECIES.value,molecular_species=bool(molecular),sum_composition=bool(info.num_carbon>0 and info.total_fa>0),individual_acyl_chains=all_acyl),
                scalar_coordinates=dict(carbon=total_carbon if info.total_fa>0 else None,double_bonds=(total_db-int(info.num_ethers) if info.extended_class.name=='ETHER_PLASMENYL' else total_db) if info.total_fa>0 else None,oxygen=species_oxygen,chain_count=int(tax['poss_fa'])+len(decorator_acyl),sphingoid=hg.lipid_category.name=='SP',linkage=('P-' if info.extended_class.name=='ETHER_PLASMENYL' else 'O-') if info.num_ethers else ''),
                acyl_coordinates=[(c['carbon'],c['double_bonds']) for c in valid] if all_acyl else [],goslin_class_id=hg.lipid_class,formula=_formula(z),headgroup_dictionary_only=bool(hg.use_headgroup and not z.lipid.fa_list))

@lru_cache(maxsize=100000)
def _goslin(s):
    global _parser
    with _lock:
        if _parser is None:_parser=LipidParser()
        results=[];errors=[]
        for p in _parser.parser_list:
            try:
                z=p.parse(s,raise_error=False)
                if z is None:continue
                if z.adduct and any(z.adduct.heavy_elements.values()):
                    errors.append('ISOTOPE_LABEL');continue
                results.append(_projection(z,p.grammar_name,s))
            except Exception as e:errors.append(type(e).__name__)
        # A dictionary-only headgroup has no domain structure to contradict
        # an expanded domain result. Prefer structured Goslin outputs under a
        # fixed rule, then require agreement between every structured grammar.
        structured=[x for x in results if not x['headgroup_dictionary_only']]
        if structured:
            if len(structured)!=len(results):errors.append('DICTIONARY_ONLY_GRAMMAR_DEFERRED')
            results=structured
        return results,errors

@lru_cache(maxsize=1)
def source_registry():
    path=Path(__file__).with_name('source_mapping_registry.json')
    if not path.exists():return {}
    return {(x['source_id'],x['original_name']):x for x in json.loads(path.read_text())['mappings']}

@lru_cache(maxsize=1)
def partial_source_registry():
    path=Path(__file__).with_name('source_partial_registry.json')
    return {(x['source_id'],x['original_name']):x for x in json.loads(path.read_text())['rules']} if path.exists() else {}

@lru_cache(maxsize=1)
def source_class_bins():
    path=Path(__file__).with_name('source_class_bin_registry.json')
    return {(x['source_id'],x['original_name']):x for x in json.loads(path.read_text())['rules']} if path.exists() else {}

def parse_lipid_name(original_name,explicit_context=None):
    context=explicit_context or {};original=str(original_name);s,rules,channel_metadata=normalize(original)
    out=dict(original_name=original,normalized_name=s,canonical_identity=None,lipid_category='unknown',lipid_class='unknown',lipid_subclass='unknown',functional_class='unknown',lipidmaps_class_id=None,species_key=None,molecular_key=None,structural_resolution='unknown',chain_roles=[],ether_modifiers=[],oxygen_modifiers={},glycan_identity='unknown',parser_grammar=None,parser_version=PARSER_VERSION,taxonomy_version=TAXONOMY_VERSION,mapping_version=MAPPING_VERSION,contract_version=CONTRACT_VERSION,mapping_rule_id=rules,source_evidence=[],parsing_status='unresolved',eligibility_by_fingerprint={k:False for k in ['lipid_class','species','molecular_species','sum_composition','individual_acyl_chains']},reason_code='SYNTAX_UNSUPPORTED',grammar_candidates=[],measurement_channel_metadata=channel_metadata)
    if original.strip().casefold() in NONLIPIDS:
        out.update(parsing_status='excluded',reason_code='CONFIRMED_NONLIPID',exclusion_evidence=NONLIPIDS[original.strip().casefold()]);return out
    if not s or len(s)>512:out['reason_code']='EMPTY_OR_TOO_LONG';return out
    class_bin=source_class_bins().get((context.get('source_id'),original))
    if class_bin:
        out.update(lipid_class=class_bin['lipid_class'],lipid_subclass=class_bin['lipid_subclass'],lipid_category='Sphingolipids',
                   structural_resolution='CLASS',parsing_status='partially_supported',reason_code='SOURCE_EXPLICIT_CLASS_SUBTOTAL',
                   source_evidence=class_bin['evidence'],mapping_rule_id=[class_bin['rule_id']],source_class_bin_annotation=class_bin,
                   annotation_authority='explicit author class subtotal; not a Goslin species parse')
        out['eligibility_by_fingerprint']['lipid_class']=True
        return out
    partial_rule=partial_source_registry().get((context.get('source_id'),original))
    if partial_rule:
        role=partial_rule['partial_role'];chain=parse_lipid_name(partial_rule['parsed_component'])
        if chain['acyl_coordinates']!=[tuple(x) for x in partial_rule['explicit_acyl_coordinates']]:
            out['reason_code']='SOURCE_PARTIAL_COMPONENT_REGRESSION';return out
        out.update(lipid_class=partial_rule['lipid_class'],lipid_subclass=partial_rule['lipid_class'],lipid_category='Sphingolipids',
                   structural_resolution=partial_rule['structural_resolution'],parsing_status='partially_supported',
                   reason_code='SOURCE_EXPLICIT_NACYL_ONLY' if role=='N_acyl' else 'SOURCE_CLASS_BINS_CHAIN_ROLE_UNVERIFIED',
                   source_evidence=partial_rule['source_evidence'],mapping_rule_id=[partial_rule['rule_id']],
                   source_mapping_version='lcm-partial-source-1',partial_source_annotation=partial_rule,
                   annotation_authority='evidence_bound_partial_source_fields; full lipid not parsed by Goslin',
                   chain_roles=[dict(role=role,carbon=c,double_bonds=d,position='unknown',bond_type='AMIDE' if role=='N_acyl' else 'unknown',modifiers={}) for c,d in partial_rule['explicit_acyl_coordinates']])
        out['eligibility_by_fingerprint'].update(lipid_class=True,individual_acyl_chains=role=='N_acyl')
        out['acyl_coordinates']=[tuple(x) for x in partial_rule['explicit_acyl_coordinates']] if role=='N_acyl' else []
        return out
    cls0,_,tail0=headgroup(s)
    registered=next((t for t in all_lipids if t['name']==cls0),None)
    native_named_structure=registered and not (tail0 or '').strip() and any(v['eligibility_by_fingerprint']['species'] for v in _goslin(original)[0])
    if registered and not (tail0 or '').strip() and registered['poss_fa']>0 and not native_named_structure:
        tax=classify(registered)
        out.update(**{k:v for k,v in tax.items() if k!='taxonomy_version'},lipid_category=CATEGORIES.get(registered['category'].name,'unknown'),
                   canonical_identity=None,structural_resolution='CLASS',parsing_status='partially_supported',
                   reason_code='REGISTERED_CLASS_ONLY_NO_STRUCTURE',parser_grammar=None,
                   annotation_authority='pinned_Goslin_class_registry; not a Goslin structure parse')
        out['eligibility_by_fingerprint']['lipid_class']=True
        return out
    # Source mappings must bind the exact source, input and row locator. A caller
    # cannot turn a bare context flag into permission to add structural detail.
    mapping=context.get('mapping') or source_registry().get((context.get('source_id'),original))
    out['source_mapping_version']=None
    if mapping:
        required=['rule_id','source_id','original_name','normalized_name','evidence_reference','source_row_locator']
        if any(not mapping.get(k) for k in required) or mapping['source_id']!=context.get('source_id') or mapping['original_name']!=original:
            out['reason_code']='UNBOUND_SOURCE_MAPPING';return out
        s,extra=safe_normalize(mapping['normalized_name']);out['normalized_name']=s
        out['source_mapping_version']=mapping.get('mapping_version',SOURCE_MAPPING_VERSION)
        out['mapping_rule_id']+=([mapping['rule_id']]+extra);out['source_evidence']=[{k:mapping[k] for k in required}]
    if context.get('source_id')=='hela_drugs_2019' and headgroup(s)[0]=='CL':
        out.update(parsing_status='ambiguous',reason_code='SOURCE_CL_HALF_COMPOSITION_UNRESOLVED',lipid_category='Glycerophospholipids',lipid_class='CL',lipid_subclass='CL',structural_resolution='CLASS',source_evidence=[{'source_id':'hela_drugs_2019','evidence_reference':'Prior source acceptance audit: half-composition convention unresolved; no four-chain structure inferred'}])
        out['eligibility_by_fingerprint']['lipid_class']=True
        return out
    parts=split_annotations(s)
    if parts:
        children=[parse_lipid_name(part) for part in parts]
        identities={(v['species_key'],v['lipid_class']) for v in children}
        if any(not v['species_key'] for v in children) or len(identities)!=1:
            out.update(parsing_status='ambiguous',reason_code='ALTERNATIVE_IDENTITY_CONFLICT',alternative_annotations=children)
            classes={v['lipid_class'] for v in children}
            if len(classes)==1 and 'unknown' not in classes:
                out.update(lipid_class=children[0]['lipid_class'],lipid_category=children[0]['lipid_category'],structural_resolution='CLASS')
                out['eligibility_by_fingerprint']['lipid_class']=True
            return out
        first=children[0]
        if len({v['canonical_identity'] for v in children})==1:
            result=copy.deepcopy(first)
        else:
            result=copy.deepcopy(first)
            result.update(canonical_identity=first['species_key'],molecular_key=None,structural_resolution='SPECIES',chain_roles=[],acyl_coordinates=[])
            result['eligibility_by_fingerprint'].update(molecular_species=False,individual_acyl_chains=False)
        result.update(original_name=original,normalized_name=s,mapping_rule_id=list(dict.fromkeys(rules+['U011'])),source_evidence=out['source_evidence'],parsing_status='normalized',reason_code='ACCEPTED_COMMON_RESOLUTION_ALTERNATIVES',measurement_channel_metadata=channel_metadata,alternative_annotations=children)
        return result
    partial=re.fullmatch(r'((?:TG|DG|MG) [^ ]+)-FA (.+)',s)
    if partial:
        parent=parse_lipid_name(partial[1]);chain=parse_lipid_name('FA '+partial[2])
        if parent['species_key'] and chain['species_key']:
            parent.update(original_name=original,normalized_name=s,mapping_rule_id=list(dict.fromkeys(rules+['U012'])),source_evidence=out['source_evidence'],partial_acyl_annotation=chain['canonical_identity'],measurement_channel_metadata=channel_metadata,parsing_status='normalized',reason_code='ACCEPTED_SPECIES_PARTIAL_CHAIN_NOT_COMPLETED')
            return parent
    native_results,native_errors=_goslin(original)
    # Original dialect is preferred when it already parses consistently. Safe
    # spelling conversion is used if original syntax fails or has a material
    # conflict; no first-success grammar is accepted without comparison.
    native_consistent=bool(native_results) and len({json.dumps({k:v[k] for k in ['species_key','formula','lipid_class','glycan_identity','scalar_coordinates']},sort_keys=True) for v in native_results})==1
    if native_consistent and not mapping and not channel_metadata and 'U013' not in rules:
        results,errors=native_results,native_errors;out['normalization_route']='goslin_native_first'
    else:
        results,errors=_goslin(s);out['normalization_route']='normalized_then_goslin'
    if not results:
        out['reason_code']='ISOTOPE_LABEL_UNSUPPORTED' if 'ISOTOPE_LABEL' in errors else 'SYNTAX_UNSUPPORTED';return out
    out['grammar_candidates']=[dict(grammar=x['parser_grammar'],identity=x['canonical_identity'],species=x['species_key'],molecular=x['molecular_key'],resolution=x['structural_resolution'],formula=x['formula']) for x in results]
    base_signatures={json.dumps({k:x[k] for k in ['species_key','formula','lipid_class','glycan_identity','scalar_coordinates']},sort_keys=True) for x in results}
    if len(base_signatures)!=1:out.update(parsing_status='ambiguous',reason_code='GRAMMAR_IDENTITY_CONFLICT');return out
    ranks={name:i for i,name in enumerate(['UNDEFINED','CLASS','CATEGORY','SPECIES','MOLECULAR_SPECIES','SN_POSITION','STRUCTURE_DEFINED','FULL_STRUCTURE','COMPLETE_STRUCTURE'])}
    chosen=copy.deepcopy(min(results,key=lambda x:ranks.get(x['structural_resolution'],0)))
    chemical_signatures={(x['canonical_identity'],x['molecular_key']) for x in results}
    common_reason='ACCEPTED_SYNTAX'
    if len(chemical_signatures)!=1:
        molecular={x['molecular_key'] for x in results}
        if len(molecular)==1 and None not in molecular:
            chosen.update(canonical_identity=next(iter(molecular)),structural_resolution='MOLECULAR_SPECIES')
            for chain in chosen['chain_roles']:chain['position']='unknown'
        else:
            chosen.update(canonical_identity=chosen['species_key'],molecular_key=None,structural_resolution='SPECIES',chain_roles=[],acyl_coordinates=[])
            chosen['eligibility_by_fingerprint'].update(molecular_species=False,individual_acyl_chains=False)
        common_reason='ACCEPTED_COMMON_GRAMMAR_RESOLUTION'
    out.update(chosen);out['parsing_status']='normalized' if rules or mapping or out['canonical_identity']!=original.strip() else 'recognized';out['reason_code']=common_reason
    if re.fullmatch(r'SE \d+:\d+',s):
        out.update(parsing_status='ambiguous',reason_code='STEROL_BACKBONE_UNRESOLVED',canonical_identity=None,species_key=None,molecular_key=None,structural_resolution='CLASS',chain_roles=[],acyl_coordinates=[],formula=None)
        out['eligibility_by_fingerprint']={k:k=='lipid_class' for k in out['eligibility_by_fingerprint']}
    # Bare sphingolipid C:DB is used in incompatible naming conventions. Native
    # parser oxygen/base defaults do not establish the deposited measurement.
    bare=out['lipid_category']=='Sphingolipids' and bool(re.fullmatch(r'\d+:\d+',(headgroup(s)[2] or '').strip()))
    evidence=mapping and mapping.get('naming_convention')=='sum_composition'
    if bare and not evidence:
        out.update(parsing_status='ambiguous',reason_code='SPHINGOLIPID_SUM_OR_NACYL_UNRESOLVED',canonical_identity=None,species_key=None,molecular_key=None,structural_resolution='CLASS',chain_roles=[],ether_modifiers=[],oxygen_modifiers={},acyl_coordinates=[])
        out['eligibility_by_fingerprint']={k:k=='lipid_class' for k in out['eligibility_by_fingerprint']}
        out['scalar_coordinates']={k:None for k in out['scalar_coordinates']}
        out['formula']=None
    if '_' in original and out['lipid_category']=='Sphingolipids' and out['molecular_key'] and out['structural_resolution'] not in ('SPECIES','CLASS'):
        out.update(canonical_identity=out['molecular_key'],structural_resolution='MOLECULAR_SPECIES')
        for chain in out['chain_roles']:chain['position']='unknown'
    if mapping and mapping.get('maximum_resolution')=='MOLECULAR_SPECIES' and out.get('molecular_key'):
        out.update(canonical_identity=out['molecular_key'],structural_resolution='MOLECULAR_SPECIES')
        for chain in out['chain_roles']:chain['position']='unknown'
    if mapping and mapping.get('maximum_resolution')=='SPECIES' and out.get('species_key'):
        out.update(canonical_identity=out['species_key'],molecular_key=None,structural_resolution='SPECIES',chain_roles=[],acyl_coordinates=[])
        out['eligibility_by_fingerprint'].update(molecular_species=False,individual_acyl_chains=False)
    # Molecular structures retain their exact glycan/linkage/oxidation identity;
    # coarse species projection is allowed only for fingerprints requesting it.
    return out

def legacy_projection(a):
    if not a['eligibility_by_fingerprint']['species']:return None
    mol=a['molecular_key'];head=a.get('lipid_subclass','unknown')
    # Keep original numerical key shape while chemistry comes from Goslin.
    molecular=head+'|'+mol[len(head):].strip() if mol and mol.startswith(head+' ') else mol
    sc=a.get('scalar_coordinates',{})
    projection=dict(cls=a['lipid_class'],key=a['species_key'],mol=molecular,acyl=[tuple(x) for x in a.get('acyl_coordinates',[])],original=a['original_name'],resolution=a['structural_resolution'],chain_count=sc.get('chain_count',0),sphingoid=sc.get('sphingoid',False),acyl_complete=a['eligibility_by_fingerprint']['individual_acyl_chains'],parser_grammar=a['parser_grammar'],canonical_annotation=a)
    if a.get('measurement_channel_metadata') or a.get('partial_acyl_annotation'):
        projection['_quantity_identity']='overlapping_channel:'+a['species_key']
    return projection

def annotation_hash(a):return hashlib.sha256(json.dumps(a,ensure_ascii=False,sort_keys=True,separators=(',',':')).encode()).hexdigest()

_canonical_properties={}
_properties_path=Path(__file__).with_name('canonical_property_registry.json')
if _properties_path.exists():_canonical_properties.update(json.loads(_properties_path.read_text())['keys'])

def register_annotation_properties(a):
    if not a.get('species_key'):return
    sc=a.get('scalar_coordinates') or {};e=a['eligibility_by_fingerprint']
    value={'class':a['lipid_class'],'linkage':sc.get('linkage',''),'carbon':sc.get('carbon') if e['sum_composition'] else None,
           'db':sc.get('double_bonds') if e['sum_composition'] else None,'oxygen':sc.get('oxygen') or 0,
           'chain_count':sc.get('chain_count',0) if e['sum_composition'] else 0,'sphingoid':sc.get('sphingoid',False)}
    with _lock:
        previous=_canonical_properties.get(a['species_key'])
        if previous is not None and previous!=value:raise ValueError('Canonical annotation property conflict: '+a['species_key'])
        _canonical_properties[a['species_key']]=value

def properties(key):
    if key in _canonical_properties:
        value=dict(_canonical_properties[key])
        for k in ('carbon','db'):
            if value[k] is None:value[k]=math.nan
        return value
    a=parse_lipid_name(key);sc=a.get('scalar_coordinates',{});elig=a['eligibility_by_fingerprint']
    return {'class':a['lipid_class'],'linkage':sc.get('linkage',''),'carbon':sc.get('carbon') if elig['sum_composition'] else math.nan,'db':sc.get('double_bonds') if elig['sum_composition'] else math.nan,'oxygen':sc.get('oxygen') or 0,'chain_count':sc.get('chain_count',0) if elig['sum_composition'] else 0,'sphingoid':sc.get('sphingoid',False)}

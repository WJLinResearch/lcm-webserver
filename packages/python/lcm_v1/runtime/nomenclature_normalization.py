"""Lipid nomenclature spelling repairs, not a parallel structure parser.

Only explicit information is transcribed into Goslin's accepted dialect.
Ion, retention and isomer/channel labels remain separate measurement metadata.
Unstated fatty acids, LCB, glycan, ether subtype and oxygen are never supplied.
"""
import re,unicodedata
from pygoslin.domain.LipidClass import all_lipids
VERSION='lcm-safe-normalization-3'
RULES=[
 dict(rule_id='U018',operation='racemic_qualifier_separation',scope='universal',evidence='Explicit racemate marker retained; stereochemistry not assigned or erased'),
 dict(rule_id='U016',operation='explicit_partial_FA_panel_notation',scope='universal',evidence='TAG(total_FAchain) and TAG total(FA chain) retain explicit total and partial chain; missing chains not inferred'),
 dict(rule_id='U017',operation='explicit_retention_suffix',scope='universal',evidence='Terminal numeric min tag retained as source channel metadata'),
 dict(rule_id='U015',operation='explicit_zero_slot_lyso_headgroup',scope='universal',evidence='One explicit vacant 0:0 slot in PC/PE/PG/PI/PS/PA denotes the lyso form; zero position retained for Goslin parsing'),
 dict(rule_id='U013',operation='N_methyl_PE_synonyms',scope='universal',evidence='MMPE=PE-NMe (HMDB0010565); DMPE=PE-NMe2 (CHEBI:189447 and PubChem9547022); original chain specificity retained'),
 dict(rule_id='U014',operation='sphingolipid_role_separator',scope='universal',evidence='Explicit LCB and N-acyl descriptors use Goslin role separator; original underscore caps resolution at molecular species'),
 dict(rule_id='U001',operation='NFKC',scope='universal',evidence='Unicode compatibility spelling; original retained'),
 dict(rule_id='U002',operation='minus_and_whitespace',scope='universal',evidence='Typographic minus and whitespace only'),
 dict(rule_id='U003',operation='ether_marker_position',scope='universal',evidence='Explicit PC-O/PC-P/PE-O/PE-P becomes PC O-/P-; no bond inferred'),
 dict(rule_id='U004',operation='goslin_registered_headgroup_alias',scope='universal',evidence='Fixed pygoslin 2.2.5 lipid class names and unique registered synonyms'),
 dict(rule_id='U005',operation='curated_unambiguous_headgroup_alias',scope='universal',evidence='AcylCarnitine/AcCa/carnitine(C:DB) -> CAR; ChE/cholesteryl ester -> CE; Hex1Cer -> generic HexCer'),
 dict(rule_id='U006',operation='outer_class_parentheses',scope='universal',evidence='Registered lipid class followed by outer composition parentheses; internal DB-position parentheses retained'),
 dict(rule_id='U007',operation='explicit_sphingoid_m_d_t_oxygen_count',scope='universal',evidence='Shorthand m/d/t denotes one/two/three oxygens; no hydroxyl position or extra chain inferred'),
 dict(rule_id='U008',operation='explicit_oxygen_count_spelling',scope='universal',evidence=';2O -> ;O2 and chain +O -> ;O; no oxygen added beyond explicitly reported count'),
 dict(rule_id='U009',operation='explicit_ion_and_retention_metadata',scope='universal',evidence='Only named ion suffix or [M...]@RT separated from neutral lipid; retained as channel metadata'),
 dict(rule_id='U010',operation='explicit_isomer_and_channel_tag',scope='universal',evidence='Isomer A/B, numeric/letter feature tag retained separately; chemical isomer not identified'),
 dict(rule_id='U011',operation='common_resolution_of_alternative_names',scope='universal',evidence='All supplied alternatives must parse and agree on class/species/modifiers; only their shared structural information retained'),
 dict(rule_id='U012',operation='partial_acyl_annotation',scope='universal',evidence='Explicit TG-total-FA annotation retains total only; partial acyl text stored, never completed into missing chains'),
]
unique={};conflicts=set()
for tax in all_lipids:
    if tax['name']=='UNDEFINED':continue
    for alias in [tax['name'],*tax.get('synonyms',[])]:
        k=alias.casefold()
        if k in unique and unique[k]!=tax['name']:conflicts.add(k)
        unique[k]=tax['name']
for k in conflicts:unique.pop(k,None)
EXPLICIT={'acylcarnitine':'CAR','acca':'CAR','carnitine':'CAR','che':'CE','cholesteryl ester':'CE','cholesterol ester':'CE','hex1cer':'HexCer','cardiolipin':'CL','ce':'CE','se':'SE','sterol ester':'SE','mmpe':'PE-NMe','dmpe':'PE-NMe2'}
all_aliases=sorted(set(unique)|set(EXPLICIT),key=len,reverse=True)

def headgroup(s):
    low=s.casefold()
    for alias in all_aliases:
        if low.startswith(alias) and (len(s)==len(alias) or s[len(alias)] in ' (_/'):
            return EXPLICIT.get(alias,unique.get(alias)),s[:len(alias)],s[len(alias):]
    return None,None,None

def normalize(name):
    original=str(name);s=unicodedata.normalize('NFKC',original).strip();rules=[];metadata=[]
    if s!=original:rules.append('U001')
    t=re.sub(r'\s+',' ',s.replace('−','-').replace('–','-').replace('—','-')).strip()
    if s!=t:rules.append('U002')
    s=t
    m=re.match(r'^\((?:±|\+/-)\)\s*',s)
    if m:metadata.append(dict(kind='racemic_stereochemistry',label=m.group(0)));s=s[m.end():];rules.append('U018')
    # Neutral lipid label and explicitly recorded channel information.
    m=re.search(r';\s*(\[M[^\]]*\][0-9]*[+-]?(?:\(?[0-9]*[+-]\)?)?@\d+(?:\.\d+)?)$',s)
    if m:metadata.append(dict(kind='ion_retention',label=m.group(1)));s=s[:m.start()].strip();rules.append('U009')
    m=re.search(r'_(\d+(?:\.\d+)?)min$',s)
    if m and headgroup(s[:m.start()])[0]:metadata.append(dict(kind='retention_time_min',label=m.group(0)));s=s[:m.start()].strip();rules.append('U017')
    m=re.search(r'(\+(?:NH4|Na|HCOO|CH3COO|H)(?:-H2O)?|-(?:H|2H))$',s)
    if m and headgroup(s[:m.start()])[0]:
        metadata.append(dict(kind='ion',label=m.group(1)));s=s[:m.start()].strip();rules.append('U009')
    m=re.search(r'\s+(?:[Ii]somer\s+[A-Za-z0-9]+)$',s)
    if m and headgroup(s[:m.start()])[0]:
        metadata.append(dict(kind='isomer_unidentified',label=m.group(0).strip()));s=s[:m.start()].strip();rules.append('U010')
    m=re.search(r'_(\d+|[A-Z]|(?:TAG|TG|PC|PE|Cer)\d+)$',s)
    if m and headgroup(s[:m.start()])[0]:
        metadata.append(dict(kind='source_channel_tag',label=m.group(0)));s=s[:m.start()].strip();rules.append('U010')
    t=re.sub(r'^(PC|PE)-(O|P)\(([^()]*)\)$',lambda m:m[1]+' '+m[2]+'-'+m[3],s)
    if t!=s:rules.append('U003');s=t
    cls,alias,tail=headgroup(s)
    if cls:
        if alias!=cls:rules.append('U013' if alias.casefold() in ('mmpe','dmpe') else 'U005' if alias.casefold() in EXPLICIT else 'U004')
        tail=tail.strip()
        if tail.startswith('_('):tail=tail[1:];rules.append('U006')
        if tail.startswith('(') and tail.endswith(')'):
            # The last close must pair the outer open, rather than a DB group.
            depth=0;outer=True
            for i,c in enumerate(tail):
                depth+=int(c=='(')-int(c==')')
                if depth==0 and i!=len(tail)-1:outer=False;break
            if outer:tail=tail[1:-1];rules.append('U006')
        if cls in ('PC','PE','PG','PI','PS','PA') and tail.count('/')==1 and (tail.startswith('0:0/') or tail.endswith('/0:0')) and tail!='0:0/0:0':
            cls='L'+cls;rules.append('U015')
        s=cls+(tail if tail.startswith('/') else ' '+tail if tail else '')
        # m/d/t apply only to sphingolipid descriptors, never generic text.
        if cls in {x['name'] for x in all_lipids if x['category'].name=='SP'}:
            t=re.sub(r'(?<![A-Za-z0-9])([mdt])(\d+:\d+(?:\([^)]*\))?)',lambda m:m[2]+';O'+str({'m':1,'d':2,'t':3}[m[1]]),s)
            if t!=s:s=t;rules.append('U007')
        t=re.sub(r';(\d+)O(?=\b|/|_|$)',r';O\1',s)
        # Explicit generic extra oxygen belongs to the preceding chain; an
        # existing O count is not added arithmetically by this spelling layer.
        t=re.sub(r'(\d+:\d+(?:\([^)]*\))?)\+O(\d*)(?=[_/)]|$)',lambda m:m[1]+';O'+m[2],t)
        if t!=s:s=t;rules.append('U008')
    if cls and cls in {x['name'] for x in all_lipids if x['category'].name=='SP'}:
        t=re.sub(r'_(?=(?:O-|P-)?\d+:\d)', '/', s)
        if t!=s:s=t;rules.append('U014')
    if cls in ('TG','DG','MG'):
        t=re.sub(r'^(TG|DG|MG) (\d+:\d+)(?:_FA|\(FA\s*)(\d+:\d+)\)?$',r'\1 \2-FA \3',s)
        if t!=s:s=t;rules.append('U016')
    return s,list(dict.fromkeys(rules)),metadata

def split_annotations(s):
    depth=0;cuts=[]
    for i,c in enumerate(s):
        if c=='(':depth+=1
        elif c==')':depth-=1
        elif depth==0 and c in ',|;':
            if c==',' and not headgroup(s[i+1:].lstrip())[0]:continue
            # Oxygen suffix ;O is part of the chain, not an alternative name.
            if c==';' and not headgroup(s[i+1:].lstrip())[0]:continue
            cuts.append(i)
    if not cuts:return []
    starts=[-1]+cuts;ends=cuts+[len(s)]
    return [s[a+1:b].strip() for a,b in zip(starts,ends)]

# High-specificity exclusions only. Failure to parse is never by itself proof
# that a compound is not a lipid. N-acyl amino acids are NOT in this list.
NONLIPIDS={
 'coa':'unacylated coenzyme A cofactor; not a fatty acyl-CoA',
 'coenzyme a':'unacylated coenzyme A cofactor; not a fatty acyl-CoA',
 '1,1,1,2,3,3,3-heptafluoropropane':'hydrofluorocarbon aerosol propellant; PubChem CID67940; https://pubchem.ncbi.nlm.nih.gov/compound/67940',
 '1,3,5-trinitrocyclohexa-1,3-diene':'small nitro-substituted ring; not a lipid hydrocarbon',
 '1,5-dinitrocyclohexa-1,4-diene':'small nitro-substituted ring; not a lipid hydrocarbon',
 '3-aminopropane-1,2-diol':'serinol, short-chain aminoalcohol; not a fatty alcohol or sphingoid lipid',
 '1-methylinosine':'purine nucleoside','inosine':'purine nucleoside','adenosine':'purine nucleoside','guanosine':'purine nucleoside','uridine':'pyrimidine nucleoside','cytidine':'pyrimidine nucleoside',
 'asparagine, dl-':'amino acid','l-asparagine':'amino acid','asparagine':'amino acid','l-glutamine':'amino acid','glutamine':'amino acid','l-glutamate':'amino acid','l-glutamic acid':'amino acid','l-lysine':'amino acid','l-arginine':'amino acid','l-serine':'amino acid','l-threonine':'amino acid','l-tryptophan':'amino acid','l-tyrosine':'amino acid','l-valine':'amino acid','l-leucine':'amino acid','l-isoleucine':'amino acid','l-phenylalanine':'amino acid','glycine':'amino acid',
 'caffeine':'purine alkaloid','o-succinyl-l-homoserine':'amino-acid pathway intermediate',"5'-phosphoribosyl-n-formylglycinamide":'purine synthesis intermediate',
}

"""Local Goslin naming adapter; preserves frozen inference and measured resolution.

Parser success validates a supported name syntax, not experimental identification.
No external parser API receives user names or abundances.
"""
from functools import lru_cache
from importlib.metadata import version
import threading
import re

import pandas as pd

_lock = threading.Lock()
_parser = None


def _source_notation(name):
    """Remove only explicit ion/retention metadata and normalize oxygen counts.

    Two labels separated by | are accepted only when their parsed chemical
    composition and explicit ether linkage agree. No isomer suffix is removed.
    """
    # General source-notation repair is permitted only when the frozen
    # complete parent+molecular+acyl identity is demonstrably unchanged.
    from deployment.web import engine
    def identity(label):
        a=engine.annotate(label)
        return (a['key'],a.get('mol'),tuple(a.get('acyl',[]))) if a else None
    notes=[]
    ion=re.fullmatch(r'(.+)\+(H|NH4|Na|HCOO|CH3COO)', name)
    if ion and identity(name) is not None and identity(name)==identity(ion.group(1)):
        name=ion.group(1);notes.append('Explicit stored ion suffix separated; neutral identity unchanged')
    outer=re.fullmatch(r'([A-Za-z][A-Za-z0-9-]*)\(([^()]+)\)',name)
    if outer:
        proposed=outer.group(1)+' '+outer.group(2)
        if identity(name) is not None and identity(name)==identity(proposed):
            name=proposed;notes.append('Outer parentheses canonicalized; molecular identity unchanged')
    cleaned = re.sub(r';\s*\[M[^\]]*\](?:\(?\d*[+-]\)?)?@\d+(?:\.\d+)?$', '', name).strip()
    cleaned = re.sub(r';(\d+)O(?=\b|/|_|$)', r';O\1', cleaned)
    explicit_oxygen = re.sub(r';O(?=$|/|_)', ';O1', cleaned)
    if explicit_oxygen != cleaned:
        previous = _parse_name(cleaned)
        proposed = _parse_name(explicit_oxygen)
        identity_fields = ('species', 'molecular')
        if (previous['status'] == proposed['status'] == 'parsed'
                and all(previous.get(k) == proposed.get(k) for k in identity_fields)):
            cleaned = explicit_oxygen
            notes.append('Oxygen count 1 made explicit; Goslin species and molecular identities unchanged')
    parts = [p.strip() for p in cleaned.split('|')]
    if len(parts) > 2 or any(not p for p in parts):
        return None, 'Unsupported or incomplete alternative annotation'
    if len(parts) == 1:
        return cleaned, '; '.join(notes+(['Explicit ion/retention metadata removed or oxygen-count notation normalized'] if cleaned != name else []))
    parsed = [_parse_name(p) for p in parts]
    if any(p['status'] != 'parsed' for p in parsed):
        return None, 'At least one supplied parent/molecular annotation is unsupported'
    if parsed[0].get('species') != parsed[1].get('species'):
        return None, 'Supplied parent and molecular annotations disagree on composition'
    linkages = [set(re.findall(r'\b([OP])-', p)) for p in parts]
    if linkages[0] != linkages[1]:
        return None, 'Supplied parent and molecular annotations disagree on explicit ether linkage'
    # Prefer explicitly supplied chains; do not derive chains from a parent.
    selected = max(range(2), key=lambda i: bool(parsed[i].get('molecular')))
    return parts[selected], 'Consistent supplied parent/molecular labels; explicit chains retained where supported'


@lru_cache(maxsize=12000)
def _parse_name(name):
    global _parser
    from pygoslin.parser.Parser import LipidParser
    from pygoslin.domain.LipidLevel import LipidLevel
    with _lock:
        if _parser is None:
            _parser = LipidParser()
        results = []
        for parser in _parser.parser_list:
            try:
                lipid = parser.parse(name, raise_error=False)
                if lipid is None:
                    continue
                species = lipid.get_lipid_string(LipidLevel.SPECIES)
                molecular = lipid.get_lipid_string(LipidLevel.MOLECULAR_SPECIES) if lipid.lipid.fa_list else ''
                results.append(dict(grammar=parser.grammar_name, normalized=lipid.get_lipid_string(),
                                    species=species, molecular=molecular,
                                    parsed_level=lipid.lipid.info.level.name))
            except Exception:
                continue
    if not results:
        return dict(status='rejected', reason='No supported Goslin grammar parsed this name')
    identities = {(x['species'], x['molecular']) for x in results}
    if len(identities) > 1:
        return dict(status='rejected', reason='Supported grammars disagree on structural identity',
                    grammar_candidates=';'.join(x['grammar'] for x in results))
    return dict(results[0], status='parsed', reason='Name syntax parsed; identification evidence remains source-dependent',
                grammar_candidates=';'.join(x['grammar'] for x in results))


def map_lipid_names(df, annotate):
    """Return input with supported names plus a complete row-wise mapping report.
    Original numeric values and indices are preserved; unresolved names stay excluded.
    """
    column = next((c for c in df if str(c).strip().lower() in ['lipid', 'lipid_name']), None)
    if column is None:
        raise ValueError('lipid column required')
    mapped = df.copy()
    rows = []
    for index, value in df[column].items():
        name = str(value).strip()
        parse_input, notation_note = _source_notation(name) if len(name) <= 512 else (None, 'Name exceeds supported length')
        result = dict(_parse_name(parse_input)) if parse_input else dict(status='rejected', reason=notation_note)
        candidate = None
        annotation = None
        if result['status'] == 'parsed':
            # Keep supported original encoding (including P- versus O-) when possible.
            for option in [parse_input, result.get('molecular'), result.get('normalized'), result.get('species')]:
                if not option:
                    continue
                try:
                    ann = annotate(option)
                except Exception:
                    ann = None
                if ann is None:
                    continue
                parent = _parse_name(ann['key'])
                # Prevent silent loss of oxidation/hydroxyl or other chemical information.
                if parent.get('species') == result.get('species'):
                    candidate, annotation = option, ann
                    break
            if candidate is None:
                result.update(status='rejected', reason='Goslin parsed the name, but frozen LCM cannot safely represent its chemical structure')
        mapped.at[index, column] = candidate
        rows.append(dict(input_row=int(index)+2, original=name, engine_input=candidate,
                         parser_input=parse_input, notation_note=notation_note,
                         lcm_parent=annotation['key'] if annotation else '',
                         lcm_molecular=annotation.get('mol') if annotation else '',
                         explicit_acyl_supported=bool(annotation and annotation['acyl']),
                         parser='pygoslin', parser_version=version('pygoslin'),
                         experimental_structure_verified=False, **result))
    report = pd.DataFrame(rows, columns=None if rows else ['status', 'engine_input'])
    report['duplicate_engine_identity'] = report.engine_input.notna() & report.engine_input.duplicated(keep=False)
    return mapped, report


def parse_analysis_input(df, opts, engine):
    mode = opts.get('name_parser', 'goslin')
    if mode not in ['legacy', 'goslin']:
        raise ValueError('Unknown lipid name parser')
    if mode == 'legacy':
        query, mapping = engine.parse_uploaded(df, opts)
        return query, mapping, None
    mapped, report = map_lipid_names(df, engine.annotate)
    if not report.status.eq('parsed').any():
        examples = '; '.join(f'row {row.input_row}: {row.original[:60]}' for row in
                             report.head(5).itertuples())
        raise ValueError('No lipid annotations were recognized. Check the names' +
                         (f' ({examples})' if examples else '') +
                         ' and use supported shorthand, such as PC 34:1 or PC 16:0_18:1.')
    query, mapping = engine.parse_uploaded(mapped, opts)
    # Retain source names alongside the names seen by the frozen parser.
    mapping = mapping.rename(columns={'original': 'engine_input'}).merge(
        report[['input_row','original']], on='input_row', how='left', validate='one_to_one')
    return query, mapping, report


def attach_name_report(result, report):
    if report is not None:
        result['tables']['lipid_name_mapping'] = report
        result['audit']['lipid_name_parser'] = dict(name='pygoslin', version=version('pygoslin'),
            parsed=int((report.status == 'parsed').sum()), rejected=int((report.status == 'rejected').sum()),
            interpretation='Syntax/structural representation audit; not experimental identification validation')
    return result

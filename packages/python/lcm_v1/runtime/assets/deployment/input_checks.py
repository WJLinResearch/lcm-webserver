"""Input checks shared by the Python CLI, R bridge and web routes."""
import csv
import io

from deployment.lipid_names import parse_analysis_input


def read_upload(content, engine, *, max_rows=10_000, max_columns=None):
    text = content.decode('utf-8-sig') if isinstance(content, bytes) else content
    reader = csv.reader(io.StringIO(text, newline=''), strict=True)
    try:
        header = [name.strip() for name in next(reader, [])]
        if not header or any(not name for name in header):
            raise ValueError('Give every CSV column a name and include a header row.')
        if len(set(header)) != len(header):
            raise ValueError('Remove duplicate CSV column names.')
        if sum(name.lower() in {'lipid', 'lipid_name'} for name in header) != 1:
            raise ValueError('Include exactly one lipid annotation column named lipid or lipid_name.')
        if max_columns and len(header) > max_columns:
            raise ValueError(f'Use no more than {max_columns} CSV columns.')
        size = 0
        for row in reader:
            if not row or (len(row) == 1 and not row[0].strip()):
                continue
            if len(row) != len(header):
                raise ValueError(f'Line {reader.line_num} has {len(row)} fields. The header has {len(header)}.')
            size += 1
        if not 1 <= size <= max_rows:
            raise ValueError(f'Include 1–{max_rows:,} lipid records below the CSV header.')
    except csv.Error as exc:
        raise ValueError(f'Invalid CSV quoting near line {reader.line_num}.') from exc
    return engine.read_csv_input(text)


def check_upload(data, options, engine):
    if not isinstance(options, dict):
        raise ValueError('Analysis settings must be a JSON object.')
    if options.get('mode', 'log2FC') == 'log2FC' and not any(
        str(name).strip().lower() == 'log2fc' for name in data.columns
    ):
        raise ValueError('Add a log2FC column for the log₂ fold-change input format.')
    query, mapping, names = parse_analysis_input(data, options, engine)
    audit = query['input_audit']
    warnings = []
    if audit['excluded_rows']:
        warnings.append(f"{audit['excluded_rows']} input record(s) were excluded. Review the lipid annotation and numeric values.")
    parent_features = len(query['summary'] if query.get('summary_only') else query['parents'])
    if options.get('fingerprint', 'S1') == 'S1' and parent_features < 15:
        warnings.append(f'{parent_features} usable lipid species. Lipid species scoring needs at least 15 shared species.')
    excluded = mapping[mapping.status.eq('excluded')][['input_row', 'original', 'reason']].copy()
    if names is not None:
        rejected = names[names.status.eq('rejected')].set_index('input_row').reason
        excluded['reason'] = excluded.input_row.map(rejected).fillna(excluded.reason)
    issues = excluded.to_dict('records')
    return query, mapping, names, {'input_rows': audit['input_rows'], 'retained_rows': audit['retained_rows'],
                                  'parent_features': parent_features,
                                  'warnings': warnings, 'issues': issues}

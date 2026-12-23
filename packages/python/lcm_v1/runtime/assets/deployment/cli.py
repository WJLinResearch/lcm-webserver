"""Shared production input adapter for CLI, R and web; frozen inference unchanged."""
from pathlib import Path
import argparse
import json
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from deployment.web import engine, load_model, analyze_query
from deployment.lipid_names import map_lipid_names
from deployment.input_checks import check_upload, read_upload


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', required=True)
    parser.add_argument('--options')
    parser.add_argument('--output', required=True)
    parser.add_argument('--library')
    parser.add_argument('--library-manifest', help='Frozen manifest required for a private development library')
    parser.add_argument('--check-input', action='store_true', help='Validate input and export excluded-row diagnostics without scoring')
    parser.add_argument('--parse-names', action='store_true', help='Export Goslin mapping only; no reference library or ranking needed')
    args = parser.parse_args()
    if args.parse_names and args.check_input:
        parser.error('Choose --parse-names or --check-input.')
    out = Path(args.output)
    if out.exists() and (not out.is_dir() or any(out.iterdir())):
        parser.error('Choose a new or empty output directory.')
    try:
        data = read_upload(Path(args.input).read_bytes(), engine)
        if args.parse_names:
            _, report = map_lipid_names(data, engine.annotate)
            out.mkdir(parents=True, exist_ok=True)
            report.to_csv(out / 'lipid_name_mapping.csv', index=False)
            return
        if not args.options or (not args.library and not args.check_input):
            parser.error('--options is required. Connectivity analysis also needs --library.')
        options = json.loads(Path(args.options).read_text())
        if not isinstance(options, dict):
            raise ValueError('Analysis settings must be a JSON object.')
        options = options.get('options', options)
        query, mapping, names, validation = check_upload(data, options, engine)
        for warning in validation['warnings']:
            print('LCM warning: ' + warning, file=sys.stderr)
        if args.check_input:
            out.mkdir(parents=True, exist_ok=True)
            mapping.to_csv(out / 'mapping.csv', index=False)
            (out / 'input_validation.json').write_text(json.dumps(validation, indent=2, ensure_ascii=False) + '\n')
            return
        query['input_audit']['input_warnings'] = validation['warnings']
        model = load_model(args.library, args.library_manifest)
        result = analyze_query(model, query, options, mapping, names)
        audit = result['audit']
        candidates = result['tables'].get('selected_fingerprint_ranking')
        scored = audit['finite_candidates'] if candidates is None else int(candidates.score.notna().sum())
        if not scored:
            message = 'No reference targets met the selected fingerprint’s common-feature and response requirements.'
            audit.setdefault('input_warnings', []).append(message)
            print('LCM warning: ' + message, file=sys.stderr)
        engine.export_result(result, out)
        print(json.dumps(audit, indent=2, ensure_ascii=False))
    except (ValueError, OSError) as exc:
        parser.exit(2, f'LCM input or reference error: {exc}\n')


if __name__ == '__main__':
    main()

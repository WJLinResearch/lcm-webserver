"""Deployment wrapper. Scientific inference is imported without modification."""
from pathlib import Path
import base64
from contextlib import closing
import hashlib
import csv
import io
import json
import os
import re
import secrets
import sqlite3
import sys
import threading
import time
import zipfile
from urllib.parse import urlsplit

from flask import Flask, Response, jsonify, request, send_from_directory, session
from werkzeug.exceptions import HTTPException
from deployment.lipid_names import attach_name_report, map_lipid_names
from deployment.input_checks import check_upload, read_upload

BASE = Path(__file__).resolve().parents[1]
APP_DIR = BASE / 'reviewer_resolution_20261205/app'
sys.path.insert(0, str(APP_DIR))
import integrated_engine as engine

SCIENCE_COMMIT = 'a08498c0b3a12a96d13496ca863162b658d5fcab'
ENGINE_SHA = hashlib.sha256((APP_DIR / 'integrated_engine.py').read_bytes()).hexdigest()
EXPECTED_ENGINE_SHA = '31014547da7a7171089a51065dce2ebb977a0db625688314627e718c7e8fdc56'
ATLAS_EXPLORER_FINGERPRINTS = ('S1', 'S2', 'C1', 'F1', 'A1')
PORTAL_ASSETS = frozenset({
    'index.html', 'style.css', 'app.js', 'csv.mjs', 'analysis.mjs', 'results-explorer.mjs',
    'measured-comparison.mjs', 'cers2-detail-rankings.json',
    'ATTRIBUTION.md', 'datasets.json', 'cers2-explorer-data.json', 'results.json',
    'example_query.csv', 'cers2-rankings.json', 'example_options.json', 'quantity_template.csv', 'samples_template.csv',
    'open_example_atlas.json.gz', 'open_example_manifest.json', 's1_target_summary.csv',
    'chain-comparison.mjs', 'atlas-upload.mjs', 'dataset-metadata.mjs', 'comparison-metadata.json',
    'upload-input.mjs', 'backend-client.mjs', 'backend.json',
    'explorer-results/study-availability.json.gz', 'explorer-results/chain-composition-manifest.json.gz',
})


def normalize_reference_ids(records):
    normalized = []
    for record in records:
        item = dict(record)
        metadata = dict(record.get('metadata', {}))
        # Older verified atlas records omit display-only fields that the scoring report reads.
        metadata.setdefault('tier', 'Not recorded')
        metadata.setdefault('DOI', '')
        item['metadata'] = metadata
        if not item['genetic_reference']:
            if not item.get('id'):
                raise RuntimeError('A non-genetic reference lacks its perturbation identity')
            condition = metadata.get('biological_condition_id')
            if condition is not None:
                if item.get('layer') != 'disease' or not isinstance(condition, str) or not condition.strip():
                    raise RuntimeError('Invalid explicit disease-condition identity')
                item['target'] = condition
            else:
                item['target'] = item['id']
        normalized.append(item)
    return normalized


def load_model(library_path=None, manifest_path=None):
    if ENGINE_SHA != EXPECTED_ENGINE_SHA:
        raise RuntimeError('Frozen inference identity changed')
    path = library_path or os.environ.get('LCM_LIBRARY')
    if not path or not Path(path).is_file():
        raise RuntimeError('Set LCM_LIBRARY to the reconstructed Extended Atlas file')
    expected = os.environ.get('LCM_LIBRARY_SHA256')
    if expected and hashlib.sha256(Path(path).read_bytes()).hexdigest() != expected:
        raise RuntimeError('Reference library checksum mismatch')
    library = engine.load(path)
    manifest_path = manifest_path or os.environ.get('LCM_LIBRARY_MANIFEST')
    digest = hashlib.sha256(Path(path).read_bytes()).hexdigest()
    if manifest_path:
        manifest = json.loads(Path(manifest_path).read_text())
        if manifest.get('library_sha256') != digest:
            raise RuntimeError('Development library does not match its frozen manifest')
        records = library['records']
        if len(records) != manifest.get('records'):
            raise RuntimeError('Development library record count differs from its manifest')
        if any(r['source'] == 'lipogrid_2026' for r in records):
            raise RuntimeError('The no-LipoGrid development library contains an excluded source')
        if sum(bool(r['admission'].get('Extended')) for r in records) != manifest.get('experimental_references'):
            raise RuntimeError('Development reference admission counts differ from the manifest')
        if os.environ.get('LCM_PUBLIC') == '1' and not manifest.get('public_release'):
            raise RuntimeError('This development library lacks approval for public redistribution/query')
        identity = dict(scope=library.get('scope', manifest.get('scientific_scope', 'development schema; see frozen manifest')), sha256=digest, manifest_sha256=hashlib.sha256(Path(manifest_path).read_bytes()).hexdigest(),
                        mode='private_development', historical292=False, public_release_approved=bool(manifest.get('public_release')))
    else:
        records = [r for r in library['records'] if r['admission']['Extended']]
        if len(records) != 292:
            raise RuntimeError('Frozen Extended library must contain exactly 292 admitted records; a development library requires its manifest')
        identity = dict(scope=library.get('scope'),sha256=digest,mode='historical_frozen292',historical292=True)
    records = [r for r in records if r['admission'].get('Extended') or r.get('layer') == 'disease']
    if not records:
        raise RuntimeError('No usable reference records were supplied')
    if len({r['id'] for r in records}) != len(records):
        raise RuntimeError('Duplicate reference identifiers in supplied library')
    model = engine.IntegratedLCM(normalize_reference_ids(records))
    model.library_identity = identity
    return model


def attach_library_identity(result, model):
    from deployment.framework_audit import attach_framework_support
    result = attach_framework_support(result)
    if hasattr(model, 'library_identity'):
        result['audit']['reference_library'] = model.library_identity
        if model.library_identity.get('mode') == 'private_development':
            result['audit']['control_background'] = dict(status='not_assessed_for_this_library',target_probability=False,
                message='The historical control-background thresholds do not apply to this reference version. Review measured support and source evidence.')
    return result


def analyze_query(model, query, options, mapping, names):
    result = model.analyze(query, options, mapping)
    if options.get('fingerprint'):
        from deployment.user_fingerprint_outputs import attach_fingerprints
        attach_fingerprints(result, query, model, options)
    from deployment.composition_modes import attach_composition_result
    attach_composition_result(result, query, model, options)
    return attach_library_identity(attach_name_report(result, names), model)




def create_app(model=None, *, ttl=1200, max_results=4, cache_bytes=64 * 1024 * 1024,
               inline_results=None):
    inline_results = (os.environ.get('LCM_INLINE_RESULTS') == '1') if inline_results is None else inline_results
    public = os.environ.get('LCM_PUBLIC') == '1'
    secret = os.environ.get('LCM_SESSION_SECRET')
    if public and not secret:
        raise RuntimeError('Public deployment requires LCM_SESSION_SECRET')
    app = Flask(__name__)
    app.config.update(MAX_CONTENT_LENGTH=12 * 1024 * 1024, SECRET_KEY=secret or secrets.token_hex(32),
                      SESSION_COOKIE_HTTPONLY=True, SESSION_COOKIE_SAMESITE='Lax',
                      SESSION_COOKIE_SECURE=public)
    hosts = os.environ.get('LCM_ALLOWED_HOSTS')
    if hosts:
        app.config['TRUSTED_HOSTS'] = hosts.split(',')
    model = model if model is not None else load_model()
    identity = getattr(model, 'library_identity', {})
    if public and identity.get('mode') == 'private_development' and not identity.get('public_release_approved'):
        raise RuntimeError('This development library lacks approval for public redistribution/query')
    portal_dir = os.environ.get('LCM_LOCAL_PORTAL_DIR')
    if public or identity.get('mode') != 'private_development':
        portal_dir = None
    atlas_queries = {
        record['id']: record for record in model.records
        if record['admission'].get('Extended') and record['layer'] in {'genetic', 'drug'}
    } if portal_dir else {}

    atlas_scores_path = os.environ.get('LCM_LOCAL_PORTAL_SCORES')
    atlas_scores_uri = None
    if portal_dir and atlas_scores_path and Path(atlas_scores_path).is_file():
        candidate = Path(atlas_scores_path).resolve().as_uri() + '?mode=ro'
        with closing(sqlite3.connect(candidate, uri=True)) as conn:
            cached_identity = conn.execute('SELECT atlas_sha256, engine_sha256 FROM identity').fetchone()
        if cached_identity == (identity.get('sha256'), ENGINE_SHA):
            atlas_scores_uri = candidate

    lock = threading.Lock()
    cache_lock = threading.Lock()
    cache = {}
    app.extensions['lcm_cache'] = cache
    app.extensions['lcm_lock'] = lock

    def purge():
        now = time.monotonic()
        for token in list(cache):
            if now - cache[token]['created'] >= ttl:
                del cache[token]

    def expire_idle_results():
        while True:
            time.sleep(min(10, max(ttl / 2, 0.02)))
            with cache_lock:
                purge()

    threading.Thread(target=expire_idle_results, daemon=True, name='lcm-result-expiry').start()

    @app.after_request
    def headers(response):
        response.headers['X-Content-Type-Options'] = 'nosniff'
        response.headers['Referrer-Policy'] = 'same-origin'
        response.headers['X-Frame-Options'] = 'DENY'
        response.headers['Cache-Control'] = 'no-store'
        response.headers['Content-Security-Policy'] = "default-src 'self'; script-src 'self' 'unsafe-inline'; style-src 'self' 'unsafe-inline'; img-src 'self' data:; connect-src 'self'; frame-ancestors 'none'; base-uri 'self'; form-action 'self'"
        if public:
            response.headers['Strict-Transport-Security'] = 'max-age=31536000'
        return response

    @app.get('/healthz')
    def health():
        return jsonify(status='ok', scientific_commit=SCIENCE_COMMIT, engine_sha256=ENGINE_SHA,
                       extended_references=sum(r['admission'].get('Extended',False) for r in model.records),
                       library=getattr(model,'library_identity',{}))

    @app.get('/')
    def index():
        return send_from_directory(BASE / 'deployment', 'index.html')

    @app.get('/docs/')
    def docs():
        return send_from_directory(BASE / 'docs', 'index.html')

    @app.get('/docs/<path:name>')
    def documentation_asset(name):
        return send_from_directory(BASE / 'docs', name)

    @app.get('/docs/images/<path:name>')
    def image(name):
        return send_from_directory(BASE / 'docs/images', name)

    @app.get('/analysis/')
    @app.get('/analysis/<path:name>')
    def local_portal(name='index.html'):
        explorer_result = re.fullmatch(
            r'explorer-results/(?:index|[0-9a-f]{20}(?:-[A-Za-z0-9-]+)?)\.json(?:\.gz)?', name)
        if (not portal_dir or request.remote_addr not in {'127.0.0.1', '::1'} or
                (name not in PORTAL_ASSETS and not explorer_result)):
            return jsonify(error='Local Analysis workspace unavailable'), 404
        return send_from_directory(portal_dir, name)

    @app.get('/api/atlas-profiles')
    def atlas_profiles():
        if not portal_dir or request.remote_addr not in {'127.0.0.1', '::1'}:
            return jsonify(error='Collected profiles are unavailable'), 404
        return jsonify(profiles=[
            {'id': record['id'], 'source': record['source'], 'layer': record['layer'],
             'target': record['target'], 'context': record['metadata']['context']}
            for record in atlas_queries.values()
        ])

    @app.post('/api/compare-atlas')
    def compare_atlas():
        if not portal_dir or request.remote_addr not in {'127.0.0.1', '::1'}:
            return jsonify(error='Collected profiles are unavailable'), 404
        origin = request.headers.get('Origin')
        if origin and urlsplit(origin).netloc != request.host:
            return jsonify(error='Submit analysis from this LCM website'), 403
        settings = request.get_json(silent=True)
        if not isinstance(settings, dict):
            return jsonify(error='Provide the query profile and fingerprint'), 400
        query_id, fingerprint = settings.get('query_id'), settings.get('fingerprint')
        reference_id = settings.get('reference_id')
        if (not isinstance(query_id, str) or query_id not in atlas_queries or
                fingerprint not in ATLAS_EXPLORER_FINGERPRINTS):
            return jsonify(error='Choose a collected query profile and a supported fingerprint'), 400
        if reference_id is not None and (
                not isinstance(reference_id, str) or reference_id not in atlas_queries or reference_id == query_id):
            return jsonify(error='Choose a different collected reference profile'), 400
        if not atlas_scores_uri:
            return jsonify(error='Precomputed rankings are unavailable for this atlas version'), 503
        params = (query_id, fingerprint)
        with closing(sqlite3.connect(atlas_scores_uri, uri=True)) as conn:
            conn.row_factory = sqlite3.Row
            if reference_id is None:
                stored = conn.execute(
                    'SELECT reference_id, score, shared_features, status FROM score '
                    'WHERE query_id = ? AND fingerprint = ?', params)
                return jsonify(rows=[dict(row) for row in stored], fingerprint=fingerprint)
            stored = conn.execute(
                'SELECT features FROM score WHERE query_id = ? AND fingerprint = ? AND reference_id = ?',
                (*params, reference_id)).fetchone()
        if stored is None:
            return jsonify(error='Precomputed feature detail unavailable'), 404
        return jsonify(features=json.loads(stored['features']))

    @app.get('/api/info')
    def info():
        examples = [dict(id=p.stem, **json.loads(p.read_text())) for p in sorted((APP_DIR.parent / 'examples').glob('*.json'))]
        return jsonify(version='1.0.0rc7+submission2', scientific_commit=SCIENCE_COMMIT,
                       loaded_engine_sha256=ENGINE_SHA, historical_methods='Frozen Species/Matched/FixedRRF',
                       references={k: sum(r['admission'].get(k, False) for r in model.records) for k in ['Full', 'Extended', 'Core']},
                       full_available=model.full_available, disease_profiles=sum(r['layer'] == 'disease' for r in model.records),
                       disease_conditions=len({r['target'] for r in model.records if r['layer'] == 'disease'}),
                       disease_source_families=len({r['source'] for r in model.records if r['layer'] == 'disease'}),
                       local_only=not public, examples=examples,
                       library=getattr(model,'library_identity',{}),
                       result_retention_minutes=0 if inline_results else ttl // 60,
                       result_delivery='browser_archive' if inline_results else 'temporary_server_cache',
                       documentation='/docs/')

    @app.get('/examples/<path:name>')
    def example(name):
        if name not in {p.name for p in (APP_DIR.parent / 'examples').iterdir() if p.suffix in ['.csv', '.json']}:
            return jsonify(error='Unknown example'), 404
        return send_from_directory(APP_DIR.parent / 'examples', name, as_attachment=True)

    def read_request_upload():
        if 'file' not in request.files:
            raise ValueError('Choose a CSV file or load the real-data example.')
        options = json.loads(request.form.get('options', '{}'))
        data = read_upload(request.files['file'].read(), engine, max_rows=5000, max_columns=65)
        return data, options

    @app.post('/api/validate-input')
    def validate_upload():
        origin = request.headers.get('Origin')
        if origin and urlsplit(origin).netloc != request.host:
            return jsonify(error='Submit validation from this LCM website'), 403
        try:
            data, options = read_request_upload()
            _, _, _, report = check_upload(data, options, engine)
            return jsonify(report)
        except (ValueError, UnicodeError) as exc:
            return jsonify(error=str(exc)), 400

    @app.post('/api/analyze')
    def analyze():
        origin = request.headers.get('Origin')
        if origin and urlsplit(origin).netloc != request.host:
            return jsonify(error='Submit analysis from this LCM website'), 403
        if not lock.acquire(blocking=False):
            return jsonify(error='Another analysis is running. Please try again shortly.'), 429, {'Retry-After': '10'}
        try:
            opts = json.loads(request.form.get('options', '{}'))
            if not isinstance(opts, dict):
                raise ValueError('Analysis settings must be a JSON object')
            atlas_id = request.form.get('atlas_profile')
            if atlas_id is not None:
                if not portal_dir or request.remote_addr not in {'127.0.0.1', '::1'}:
                    return jsonify(error='Collected profiles are unavailable'), 404
                record = atlas_queries.get(atlas_id)
                if not record:
                    raise ValueError('Choose a collected experimental profile')
                if 'file' in request.files:
                    raise ValueError('Choose a collected profile or upload a CSV')
                q = dict(record['profile'], source=record['source'], id=record['id'])
                mapping = names = None
            else:
                data, _ = read_request_upload()
                q, mapping, names, validation = check_upload(data, opts, engine)
                q['input_audit']['input_warnings'] = validation['warnings']
            res = analyze_query(model, q, opts, mapping, names)
            archive = engine.result_zip(res)
            if len(archive) > cache_bytes:
                raise ValueError('Result exceeds the download size limit; use the CLI for this input')
            token = None
            if inline_results:
                # Keep JSON/base64 below Cloud Run's 32 MiB non-streaming HTTP/1 limit.
                # These are transport limits, not changes to scientific eligibility.
                if len(archive) > 16 * 1024 * 1024:
                    return jsonify(error='Complete result exceeds the browser delivery limit. Use the CLI for this input.'), 413
            else:
                token = secrets.token_hex(24)
                if 'owner' not in session:
                    session['owner'] = secrets.token_hex(24)
                with cache_lock:
                    purge()
                    while cache and (len(cache) >= max_results or sum(len(x['zip']) for x in cache.values()) + len(archive) > cache_bytes):
                        del cache[next(iter(cache))]
                    cache[token] = dict(zip=archive, created=time.monotonic(), owner=session['owner'], tables=list(res['tables']))
            show = ['positive', 'inverse', 'all_rankings', 'profiles', 'paired_features', 'mapping',
                    'structural_evidence', 'biological_evidence', 'comparison_eligibility', 'four_view_rankings',
                    'query_carrier_remodeling', 'paired_carrier_remodeling',
                    'profile_scoring_support', 'source_score_contributions', 'leave_one_class_out', 'exact_panel_stratified_results', 'selected_fingerprint_ranking',
                    'fingerprint_heatmap', 'selected_fingerprint_validation']
            if names is not None:
                show.append('lipid_name_mapping')
            show = [k for k in show if k in res['tables']]
            tables = {k: engine.clean(res['tables'][k].head(500)) for k in show}
            payload = dict(token=token, audit=res['audit'], tables=tables,
                           table_rows={k: len(res['tables'][k]) for k in show}, preview_limit=500,
                           result_delivery='browser_archive' if inline_results else 'temporary_server_cache')
            if inline_results:
                payload.update(zip_base64=base64.b64encode(archive).decode('ascii'),
                               zip_sha256=hashlib.sha256(archive).hexdigest())
            response = jsonify(payload)
            if inline_results and response.calculate_content_length() > 30 * 1024 * 1024:
                return jsonify(error='Complete response exceeds the browser delivery limit. Use the CLI.'), 413
            return response
        except (ValueError, UnicodeError, json.JSONDecodeError) as exc:
            return jsonify(error=str(exc)), 400
        except HTTPException:
            raise
        except Exception:
            # Do not log user uploads, values, filenames, or raw exception text.
            app.logger.error('LCM analysis failed; inspect locally with a reproducible input')
            return jsonify(error='Analysis could not be completed. Check the input guide or use the CLI for diagnosis.'), 500
        finally:
            lock.release()

    @app.post('/api/parse-names')
    def parse_names_only():
        origin = request.headers.get('Origin')
        if origin and urlsplit(origin).netloc != request.host:
            return jsonify(error='Submit name mapping from this LCM website'), 403
        if 'file' not in request.files:
            return jsonify(error='Choose a CSV or load an example'), 400
        try:
            df = read_upload(request.files['file'].read(), engine, max_rows=5000, max_columns=65)
            _, report = map_lipid_names(df, engine.annotate)
            return jsonify(rows=engine.clean(report), parser='pygoslin',
                           interpretation='Name syntax audit, not experimental identification validation')
        except (ValueError, UnicodeError) as exc:
            return jsonify(error=str(exc)), 400

    @app.get('/api/export/<token>')
    def export(token):
        with cache_lock:
            purge()
            result = cache.get(token)
            if not result or result['owner'] != session.get('owner'):
                return jsonify(error='Result expired or belongs to another browser session. Run the analysis again.'), 404
            return Response(result['zip'], mimetype='application/zip', headers={'Content-Disposition': 'attachment; filename="LCM_results.zip"'})

    @app.get('/api/table/<token>/<name>')
    def evidence_table(token, name):
        with cache_lock:
            purge()
            result = cache.get(token)
            if not result or result['owner'] != session.get('owner') or name not in result['tables']:
                return jsonify(error='Result unavailable; run the analysis again'), 404
            archive = result['zip']
        target = request.args.get('target', '')
        if len(target) > 256:
            return jsonify(error='Invalid candidate'), 400
        rows, total, ids = [], 0, set()
        with zipfile.ZipFile(io.BytesIO(archive)) as z:
            if target:
                with z.open('profiles.csv') as raw:
                    for row in csv.DictReader(io.TextIOWrapper(raw, encoding='utf-8')):
                        if row.get('reference_target') == target:
                            ids.add(row.get('reference_id'))
            with z.open(name + '.csv') as raw:
                for row in csv.DictReader(io.TextIOWrapper(raw, encoding='utf-8')):
                    key = row.get('target', row.get('reference_target'))
                    if target and ((key is not None and key != target) or
                                   (key is None and 'reference_id' in row and row['reference_id'] not in ids)):
                        continue
                    total += 1
                    if len(rows) < 500:
                        rows.append(row)
        return jsonify(rows=rows, total_rows=total, preview_limit=500)

    @app.errorhandler(HTTPException)
    def http_error(exc):
        message = 'Upload exceeds the 12 MB limit' if exc.code == 413 else exc.description
        return jsonify(error=message), exc.code

    return app

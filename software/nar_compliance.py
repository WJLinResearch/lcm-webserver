"""NAR preparation UI and documentation. Numerical engine remains frozen RC3."""
from pathlib import Path
import json,html
from flask import request,jsonify,send_from_directory,Response
HERE=Path(__file__).parent;WEB=HERE/'web';EX=WEB/'nar_examples'
def register_nar(app,model):
 original_example=app.view_functions['example']
 def example():
  if request.args.get('mode')=='samples' and not request.args.get('case'):return original_example()
  key=request.args.get('case','decr2')
  if key not in ['cers2','decr2']:return jsonify(error='Unknown example case'),400
  return jsonify(json.loads((EX/(key+'.json')).read_text()))
 app.view_functions['example']=example
 @app.get('/api/nar/examples')
 def nar_examples():return jsonify(cases=['cers2','decr2'],version=model.version['version'],role='Real existing profile replays; not independent validation')
 @app.get('/nar-tutorial.mjs')
 def nar_js():return send_from_directory(WEB,'nar-tutorial.mjs')
 @app.get('/downloads/<name>')
 def nar_download(name):
  if name in ['python_example.py','R_example.R','INPUT_OUTPUT_SCHEMAS.json','lcm_research-1.1.0-py3-none-any.whl','lcm_research-1.1.1-py3-none-any.whl','lcm_research-1.1.3-py3-none-any.whl','LCMresearch_1.1.3.tar.gz','LCMresearch_1.1.0.tar.gz','LCMresearch_1.1.1.tar.gz']:return send_from_directory(WEB/'nar_docs',name,as_attachment=True)
  if name in ['cers2.csv','decr2.csv','cers2_output.json','decr2_output.json']:return send_from_directory(EX,name,as_attachment=True)
  return jsonify(error='Download not available'),404
 @app.get('/api-doc')
 def nar_apidoc():return page('API tutorial', (WEB/'nar_docs/API_REFERENCE.html').read_text())
 @app.get('/tutorial')
 def nar_tutorial():return page('Quick start and examples',(WEB/'nar_docs/TUTORIAL.html').read_text())
 @app.get('/privacy')
 def nar_privacy():return page('Privacy and retention','<p>Do not submit patient-identifiable or sensitive personal data. CSV requests are limited to 12 MiB. Synchronous API uploads are processed in request memory. Resumable web analyses use a private temporary job store, protected by a random bearer token in the bookmark fragment. Anyone you give that full link can read the results. Tokens are sent only in Authorization headers, not query strings. No login, email or tracking cookies are required.</p><p>Temporary job records retain the upload until all requested analyses finish, or until deletion or expiry. Results expire 24 hours after submission under the current configuration. Access is rejected at expiry. Production uses private Cloud Storage objects with conditional state writes and fenced renewable execution leases. Opportunistic cleanup and Cloud Storage lifecycle rules remove expired records; physical deletion is asynchronous and can occur after access expires. Local development uses a private local store with a periodic janitor. A disconnect pauses further configurations; the active configuration can finish. Reopen the private bookmark to resume. A deleted or expired job cannot be recovered. Downloaded files remain on your device.</p><p>Server access logs exclude raw request bodies and Authorization headers. Cloud platform request metadata follows the configured Cloud Logging retention. No third-party cookies are set. Numerical caches are cleared under the analysis lock.</p>')
 @app.get('/license')
 def nar_license():return page('MIT License','<p>LCM software owned by Wen-Jen Lin is available under the MIT License. The web service is freely accessible for research use. Third-party software and source datasets retain their own licences and attribution requirements and are not automatically relicensed MIT. The independent source release is available at <a href="https://github.com/WJLinResearch/lcm-webserver">GitHub</a>. The preceding website software 1.1.6 source is archived at <a href="https://doi.org/10.5281/zenodo.25770367">Zenodo</a>. The <a href="https://github.com/WJLinResearch/lcm-webserver">GitHub repository</a> contains subsequent source versions. The software archive does not include or license the controlled numerical catalog.</p><pre>'+html.escape((WEB/'nar_docs/MIT_LICENSE.txt').read_text())+'</pre>')
 @app.get('/api/nar/endpoints')
 def nar_endpoints():return jsonify(endpoints=[dict(path=str(r),methods=sorted(r.methods-{'OPTIONS','HEAD'})) for r in app.url_map.iter_rules() if str(r).startswith('/api/')],version=model.version)
def page(title,body):return Response('<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>'+html.escape(title)+'</title><style>body{max-width:940px;margin:2rem auto;padding:1rem;font:18px/1.6 system-ui;color:#172f3b}pre{white-space:pre-wrap;overflow-wrap:anywhere;background:#f1f5f7;padding:1rem}a{color:#006c91}table{border-collapse:collapse}td,th{padding:.5rem;border:1px solid #b7c4cd}</style><a href="/">LCM home</a><h1>'+html.escape(title)+'</h1>'+body+'</html>',mimetype='text/html')

from integrated_engine import *
import argparse
p=argparse.ArgumentParser(description='One numerical-input to connectivity/evidence/export workflow')
p.add_argument('--input',required=True);p.add_argument('--options',required=True,help='JSON file using the same controls as the web form');p.add_argument('--output',required=True);p.add_argument('--library',help='Optional reconstructed frozen-atlas JSON.gz; default local atlas')
a=p.parse_args();opts=json.loads(Path(a.options).read_text());opts=opts.get('options',opts);df=read_csv_input(Path(a.input).read_bytes());q,mapping=parse_uploaded(df,opts);model=IntegratedLCM([r for r in load(a.library)['records'] if r['admission']['Extended']] if a.library else None);r=model.analyze(q,opts,mapping);export_result(r,a.output);print(json.dumps(r['audit'],indent=2,ensure_ascii=False))

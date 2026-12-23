#!/usr/bin/env python3
"""Bounded downloads of existing numerical sources, validated before processing."""
from pathlib import Path
import argparse,json,hashlib,urllib.request,zipfile,io
SOURCES={
 'spiegel':dict(url='https://ndownloader.figshare.com/files/35886947',sha256='017f95862d95cc4c58650b1cf951af9b29393e356754c322c07acecefceea44c',filename='spiegel_TableS04.xlsx'),
 'neural':dict(url='https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13418745/supplementaryFiles',sha256='ae9ac3de99dd276f6b7ff3ed5178792f74435e974b3ee44f9ca73f4bdca5f777',filename='neural_supplement.zip')}
def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('source',choices=SOURCES);p.add_argument('--output',required=True);a=p.parse_args();s=SOURCES[a.source];out=Path(a.output);out.mkdir(parents=True,exist_ok=True);path=out/s['filename']
 if not path.exists():
  with urllib.request.urlopen(s['url'],timeout=60) as response:
   payload=response.read(60000001)
  if len(payload)>60000000:raise ValueError('Public source exceeds 60MB acquisition bound')
  path.write_bytes(payload)
 h=hashlib.sha256(path.read_bytes()).hexdigest()
 if s['sha256'] and h!=s['sha256']:raise ValueError('Source version changed;retain original and review before processing')
 if a.source=='neural':
  with zipfile.ZipFile(path) as z:
   inner=z.read('sciadv.aeh9771_tables_s2_to_s14.zip')
  with zipfile.ZipFile(io.BytesIO(inner)) as z:table=z.read('aeh9771_table_s9.xlsx')
  if hashlib.sha256(table).hexdigest()!='2e7c554919556a29599e7d75f22a5fe480dc22751dd73500406c60155e1acfa6':raise ValueError('Exact Table S9 source member changed')
  (out/'aeh9771_table_s9.xlsx').write_bytes(table)
 (out/(a.source+'_acquisition.json')).write_text(json.dumps(dict(url=s['url'],sha256=h,bytes=path.stat().st_size,redistribution='download at end user;source quantities not bundled',new_validation=False),indent=2));print(path)
if __name__=='__main__':main()

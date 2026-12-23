"""Authorized LCM API client; the controlled catalog is not bundled."""
import requests
class LCMClient:
 def __init__(self,url,token=None,timeout=180):
  self.url=url.rstrip('/');self.session=requests.Session();self.timeout=timeout
  if not self.url.startswith(('https://','http://127.0.0.1:','http://localhost:')):raise ValueError('Use HTTPS or a local development endpoint')
  if token:self.session.headers['Authorization']='Bearer '+token
 def health(self):
  r=self.session.get(self.url+'/api/health',timeout=self.timeout);r.raise_for_status();return r.json()
 def analyze(self,text,options=None):
  r=self.session.post(self.url+'/api/analyze',json={'csv':text,'options':options or {}},timeout=self.timeout);r.raise_for_status();return r.json()

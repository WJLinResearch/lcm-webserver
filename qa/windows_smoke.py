import importlib.metadata as im,json,platform
from lcm_v1 import prepare_input
from lcm_v1.local_cli import execute
csv='lipid,log2FC\n'+'\n'.join('PC '+str(n)+':1,'+str((n-25)/10) for n in range(26,46))+'\n'
q,m,v=prepare_input(csv,{'mode':'log2FC'})
r=execute({'operation':'compare','query':csv,'reference':csv,'configuration':'S1|abundance','options':{'mode':'log2FC'},'reference_options':{'mode':'log2FC'}})
assert len(m)==20 and abs(r['score']-1)<1e-12
print(json.dumps({'status':'PASS','OS':platform.system(),'arch':platform.machine(),'python':platform.python_version(),'distribution':im.version('lcm-research'),'rows':len(m),'self_similarity':r['score']}))
open('synthetic.csv','w').write(csv)

assert __import__("platform").system()=="Windows"
assert im.version("lcm-research")=="1.1.0"

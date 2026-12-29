"""Original reader branches reused unchanged from frozen recovery, with paths remapped.
No saved quantities or benchmark outputs are inputs.
"""
from pathlib import Path
import numpy as np
import re
R=Path("ORIGINAL_SOURCE_ROOT")
def capture(o,pd):
 pid=o['id'];names=[];q=[];c=[];classes=[];classonly=False
 base=R/'lipid-perturbation/atlas_reconstruction_20261204/data/public_reconstruction_inputs/breakthrough_20261202/data/numerical'
 if pid.startswith('cers6_neuron|'):
  t=int(pid.split('|')[1][:-1])//3;p=base/'cers6_extracted/Source Data Supplementary Fig. 2.xlsx'
  for cls,sh,start,ncol in [('Cer','Supplementary Fig. 2c',1,0),('SM','Supplementary Fig. 2f',12,11),('HexCer','Supplementary Fig. 2g',12,11)]:
   df=pd.read_excel(p,sh,header=None)
   for i in range(6,len(df)):
    name=str(df.iat[i,ncol])
    if not re.fullmatch(r'C\d+:\d+',name):continue
    names.append(cls+' N-acyl '+name);classes.append(cls);c.append(pd.to_numeric(df.iloc[i,start+4*t:start+4*t+4],errors='coerce').to_numpy(float));q.append(pd.to_numeric(df.iloc[i,start+20+4*t:start+24+4*t],errors='coerce').to_numpy(float))
  q=np.asarray(q).T;c=np.asarray(c).T;c=c[np.isfinite(c).any(1)];q=q[np.isfinite(q).any(1)]
 elif pid=='cers6_mouse|HFD':
  p=base/'cers6_extracted/Source Data Supplementary Fig. 3.xlsx'
  for cls,sh in [('Cer','Supplementary Fig. 3d'),('SM','Supplementary Fig. 3e'),('HexCer','Supplementary Fig. 3f')]:
   df=pd.read_excel(p,sh,header=None)
   for i in range(7,len(df)):
    name=str(df.iat[i,0])
    if not re.fullmatch(r'C\d+:\d+',name):continue
    names.append(cls+' N-acyl '+name);classes.append(cls);c.append(pd.to_numeric(df.iloc[i,1:8],errors='coerce').to_numpy(float));q.append(pd.to_numeric(df.iloc[i,8:14],errors='coerce').to_numpy(float))
  q=np.asarray(q).T;c=np.asarray(c).T
 elif pid in ['islet2023|islet','islet2023|INS1E']:
  typ=pid.split('|')[1];p=base/'islet_41556_2022_1027_MOESM4_ESM.xlsx';sh,n,starts=('SFigure 1',4,[61,81,101]) if typ=='islet' else ('SFigure 2',3,[10,29,48]);df=pd.read_excel(p,sh,header=None)
  for cls,start in zip(['Cer','SM','HexCer'],starts):
   for i in range(start,len(df)):
    name=str(df.iat[i,0])
    if not re.fullmatch(r'\d+:\d+',name):break
    names.append(cls+' N-acyl '+name);classes.append(cls);c.append(pd.to_numeric(df.iloc[i,1:n+1],errors='coerce').to_numpy(float));q.append(pd.to_numeric(df.iloc[i,n+1:2*n+1],errors='coerce').to_numpy(float))
  q=np.asarray(q).T;c=np.asarray(c).T
 elif pid=='tofa|Huh7':
  p=base/'tofa_Huh7.xlsx';df=pd.read_excel(p);aliases={'Cer d18:0':'DhCer','Cer d18:1':'Cer','HexCER':'HexCer','LacCER':'LacCer'};names=[aliases.get(x,x) for x in df.columns[2:]];q=df[df.GroupName=='Huh7 cells + TOFA'].iloc[:,2:].to_numpy(float);c=df[df.GroupName=='Huh7 cells + DMSO'].iloc[:,2:].to_numpy(float);classonly=True
 elif pid=='development_expansion|ADIPOR2|testis':
  p=R/'lipid-perturbation/reviewer_resolution_20261205/data/s41467-024-46718-6_41467_2024_46718_MOESM8_ESM.xlsx';df=pd.read_excel(p,'Figure S4',header=None)
  for _,row in df.iterrows():
   name=str(row.iloc[1]).strip();v=pd.to_numeric(row.iloc[[12,13,14,15,2,3,4,5,6,7,8]],errors='coerce').to_numpy(float)
   if name and name!='nan':names.append(name);q.append(v[:4]);c.append(v[4:])
  q=np.asarray(q).T;c=np.asarray(c).T
 elif pid.startswith('development_expansion|LPCAT3|'):
  diet=pid.split('|')[-1];h=['NCD','HFDn6','HFDsfa','HFDn3'].index(diet);p=R/'lipid-perturbation/reviewer_resolution_20261205/data/42255_2025_1320_MOESM3_ESM.xlsx';df=pd.read_excel(p,'Table S1. In vivo lipidomics',header=None)
  for _,row in df.iloc[3:].iterrows():
   name=str(row.iloc[1]).strip()
   if not name or name=='nan':continue
   names.append(name);q.append(pd.to_numeric(row.iloc[list(range(7+10*h,12+10*h))],errors='coerce').to_numpy(float));c.append(pd.to_numeric(row.iloc[list(range(2+10*h,7+10*h))],errors='coerce').to_numpy(float))
  q=np.asarray(q).T;c=np.asarray(c).T
 else:return 0,['Independent original-sample adapter unavailable']

 return dict(names=names,values=np.concatenate([q,c]).T,classes=classes,class_only=classonly)

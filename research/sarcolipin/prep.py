import numpy as np,sys,subprocess as sp
from scipy.spatial.transform import Rotation
from scipy.spatial.distance import cdist
from pathlib import Path
def ca(file,chain):
 return {int(l[22:26]):np.array([float(l[i:i+8]) for i in (30,38,46)]) for l in open(file+'.pdb') if l.startswith('ATOM') and l[21]==chain and l[12:16].strip()=='CA'}
sln=ca('opm4h1w','B')
idx=[93,96,97,100,104,797,798,801,802,805,806,936,939,940,943,947,952,953]
def fit(A,B):
 p=np.mean(A,0);q=np.mean(B,0);rot=Rotation.align_vectors(B-q,A-p)[0]
 return lambda x:rot.apply(x-p)+q
groove=np.array([sln[i] for i in range(7,28)])
ranges=[(52,79),(86,116),(251,320),(746,816),(830,859),(893,991)]
a=ca('opm4h1w','A')
ids=idx
def pump():
 out='';ss='';lines=open('opm4h1w.pdb').readlines()
 helix={i for l in open('4h1w.pdb') if l.startswith('HELIX') and l[19]=='A' for i in range(int(l[21:25]),int(l[33:37])+1)}
 for ch,(x,y) in zip('ABCDEF',ranges):
  for l in lines:
   if l.startswith('ATOM') and l[21]=='A' and x<=int(l[22:26])<=y:
    if l[17:20]=='ILE' and l[12:16].strip()=='CD1':l=l[:12]+' CD '+l[16:]
    out+=l[:21]+ch+l[22:]
    if l[12:16].strip()=='CA':ss+='H' if int(l[22:26]) in helix else 'C'
  out+='TER\n'
 Path('pump.pdb').write_text(out+'END\n')
 Path('ss').write_text(ss)
 print(groove[[0,10,20]],'axis',groove[-3:].mean(0)-groove[:3].mean(0),'out',groove.mean(0)-np.mean([a[i] for i in ids],0))
 print(len(ss),np.array([a[i] for x,y in ranges for i in range(x,y+1)]).min(0),np.array([a[i] for x,y in ranges for i in range(x,y+1)]).max(0))
 assert len(ss)==sum(y-x+1 for x,y in ranges) and ss.count('H')>200
 Path('pump2').mkdir(exist_ok=True)
 with open('pump2/pump.log','w') as fp:
  sp.run(('martinize2 -f ../pump.pdb -x pumpCG.pdb -o pump.top -ss '+ss+' -name Pump -ff martini3001 -p backbone -pf 1000 -cys none -nter none -cter none').split(),cwd='pump2',stdout=fp,stderr=fp,check=True)
if __name__=='__main__':pump()

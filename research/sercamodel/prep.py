import numpy as np,sys,subprocess as sp
from scipy.spatial.transform import Rotation
from scipy.spatial.distance import cdist
from pathlib import Path
def ca(file,chain):
 return {int(l[22:26]):np.array([float(l[i:i+8]) for i in (30,38,46)]) for l in open(file+'.pdb') if l.startswith('ATOM') and l[21]==chain and l[12:16].strip()=='CA'}
a=ca('opm','A');ref=ca('4h1w','A');sln=ca('4h1w','B')
idx=[93,96,97,100,104,797,798,801,802,805,806,936,939,940,943,947,952,953]
ids=[i if i<200 else i-1 for i in idx]
def fit(A,B):
 p=np.mean(A,0);q=np.mean(B,0);rot=Rotation.align_vectors(B-q,A-p)[0]
 return lambda x:rot.apply(x-p)+q
place=fit([ref[i] for i in idx],[a[i] for i in ids])
groove=place([sln[i] for i in range(7,28)])
ranges=[(52,116),(250,319),(745,815),(829,858),(892,990),(1013,1035)]
def pump():
 out='';ss='';lines=open('opm.pdb').readlines()
 helix={i for l in lines if l.startswith('HELIX') for i in range(int(l[21:25]),int(l[33:37])+1)}
 for ch,(x,y) in zip('ABCDEF',ranges):
  for l in lines:
   if l.startswith('ATOM') and x<=int(l[22:26])<=y:
    out+=l[:21]+ch+l[22:]
    if l[12:16].strip()=='CA':ss+='H' if int(l[22:26]) in helix else 'C'
  out+='TER\n'
 Path('pump.pdb').write_text(out+'END\n')
 Path('ss').write_text(ss)
 print(groove[[0,10,20]],'axis',groove[-3:].mean(0)-groove[:3].mean(0),'out',groove.mean(0)-np.mean([a[i] for i in ids],0))
 print(len(ss),np.array([a[i] for x,y in ranges for i in range(x,y+1)]).min(0),np.array([a[i] for x,y in ranges for i in range(x,y+1)]).max(0))
if __name__=='__main__':pump()

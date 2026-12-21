from prep import *
import random,PeptideBuilder as PB
from Bio.PDB import PDBIO
import os
pt='MVITSGNDEDRGGQEKESKEESVLAMLGIIGTILNLIVIIFVYIYTTL'[23:44]
li='MQSLISPVTKAILVALFIFAILLILYVILWYICRDVDCDHGI'[10:31]
seq={'pt':pt,'li':li,'scr':''.join(random.Random(104).sample(pt,len(pt))),'lscr':''.join(random.Random(104).sample(li,len(li))),'sln':'MGINTRELFLNFTIVLITVILMWLLVRSYQY'[6:27]}
def atomlines(p):return [l for l in open(p) if l.startswith('ATOM')]
def xyz(lines):return np.array([[float(l[i:i+8]) for i in (30,38,46)] for l in lines])
def run(s):
 with open('build.log','a') as fp:sp.run(s,shell=True,check=True,stdout=fp,stderr=fp)
def build(n,deg):
 folder=Path(n+str(deg));folder.mkdir(exist_ok=True);os.chdir(folder)
 s=seq[n]
 io=PDBIO();io.set_structure(PB.make_structure(s,[-57]*20,[-47]*20));io.save('pep.pdb')
 if not Path('Pep_0.itp').exists():run('martinize2 -f pep.pdb -x pepCG.pdb -o pep.top -ss H -name Pep -ff martini3001 -nter none -cter none -cys none -bonds-fudge 0.95')
 assert 'Pep_1' not in Path('pep.top').read_text()
 lines=atomlines('pepCG.pdb')
 X=xyz(lines);bb=[i for i,l in enumerate(lines) if l[12:16].strip()=='BB']
 assert len(bb)==21
 X=fit(X[bb],groove)(X)
 axis=groove[-4:].mean(0)-groove[:4].mean(0);axis/=np.linalg.norm(axis)
 c=groove.mean(0)
 X=Rotation.from_rotvec(axis*np.radians(deg)).apply(X-c)+c
 pl=atomlines('../pump2/pumpCG.pdb')
 Y=xyz(pl)
 for shift in np.arange((13.25 if deg==0 else 11.25) if n in ['lscr','li'] else 10.75,15,.25):
  p=X+[shift,0,0]
  if cdist(p,Y).min()>4.4:break
 print(n,s,deg,shift,cdist(p,Y).min(),len(pl),len(lines),flush=True)
 full=pl+lines
 Path('all.pdb').write_text(''.join(l[:6]+f'{i+1:5}'+l[11:21]+(l[21] if i<len(pl) else 'G')+l[22:30]+''.join(f'{v:8.3f}' for v in r)+l[54:] for i,(l,r) in enumerate(zip(full,np.vstack((Y,p)))))+'END\n')
 run('insane -f all.pdb -o box.gro -p raw.top -x 9 -y 9 -z 9 -pbc rectangular -l POPC -sol W -salt 0.15 -charge -15 -a 0.63')
 top=''.join('#include "../martini_v3.0.0'+ext+'.itp"\n' for ext in ('','_phospholipids_v1','_ions_v1','_solvents_v1'))
 top+=''.join('#include "../pump2/Pump_'+str(i)+'.itp"\n' for i in range(6))+'#include "Pep_0.itp"\n[ system ]\nmembrane\n[ molecules ]\n'
 top+=''.join('Pump_'+str(i)+' 1\n' for i in range(6))+'Pep_0 1\n'
 top+=''.join(l for l in open('raw.top') if l.split() and l.split()[0] in ['POPC','W','NA','CL','NA+','CL-']).replace('NA+','NA').replace('CL-','CL')
 Path('sys.top').write_text(top)
 g=Path('box.gro');g.write_text(g.read_text().replace('NA+','NA ').replace('CL-','CL '))
 os.chdir('..')
if __name__=='__main__':build(sys.argv[1],int(sys.argv[2]))

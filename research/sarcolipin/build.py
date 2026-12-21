from prep import *
from Bio.SeqUtils import seq1
from Bio.PDB import PDBIO
import PeptideBuilder as PB
import random,os,shutil,csv
native=''.join(seq1(l[17:20]) for l in open('4h1w.pdb') if l.startswith('ATOM') and l[21]=='B' and l[12:16].strip()=='CA' and 7<=int(l[22:26])<=27)
assert native=='ELCLNFTVVLITVILIWLLVR'
seq={'sln':native,'scr':native[0]+''.join(random.Random(104).sample(native[1:-1],19))+native[-1]}
def atomlines(p):return [l for l in open(p) if l.startswith('ATOM')]
def xyz(lines):return np.array([[float(l[i:i+8]) for i in (30,38,46)] for l in lines])
def run(s):
 with open('build.log','a') as f:sp.run(s.split(),stdout=f,stderr=f,check=True)
def charge(file):
 q=0
 b=False
 for l in open(file):
  if l.startswith('['):b=l.startswith('[ atoms ]')
  if b and l.split() and l.split()[0].isdigit():q+=float(l.split()[6])
 return int(q)
def peptide(n):
 d=Path(n+'0');d.mkdir(exist_ok=True);os.chdir(d)
 io=PDBIO();io.set_structure(PB.make_structure(seq[n],[-57]*20,[-47]*20));io.save('pep.pdb')
 run('martinize2 -f pep.pdb -x pepCG.pdb -o pep.top -ss H -name Pep -ff martini3001 -nter none -cter none -cys none -bonds-fudge 0.95')
 assert 'Pep_1' not in Path('pep.top').read_text()
 lines=atomlines('pepCG.pdb')
 bb=[i for i,l in enumerate(lines) if l[12:16].strip()=='BB']
 assert len(bb)==21 and charge('Pep_0.itp')==0
 X=xyz(lines)
 X=fit(X[bb],groove)(X)
 os.chdir('..')
 return lines,X
def build(n,deg,lines,p,pl,Y,q):
 d=Path(n+str(deg));d.mkdir(exist_ok=True)
 if deg:
  for f in ['pep.pdb','pepCG.pdb','pep.top','Pep_0.itp']:
   shutil.copyfile(Path(n+'0')/f,d/f)
 os.chdir(d)
 os.environ['INSANE_SEED']='4924'
 full=pl+lines
 Path('all.pdb').write_text(''.join(l[:6]+f'{i+1:5}'+l[11:21]+(l[21] if i<len(pl) else 'G')+l[22:30]+''.join(f'{v:8.3f}' for v in r)+l[54:] for i,(l,r) in enumerate(zip(full,np.vstack((Y,p)))))+'END\n')
 run(f'insane -f all.pdb -o box.gro -p raw.top -x 9 -y 9 -z 9 -pbc rectangular -l POPC -sol W -salt 0.15 -charge {q} -a 0.63')
 top=''.join('#include "../martini_v3.0.0'+ext+'.itp"\n' for ext in ('','_phospholipids_v1','_ions_v1','_solvents_v1'))
 top+=''.join('#include "../pump2/Pump_'+str(i)+'.itp"\n' for i in range(6))+'#include "Pep_0.itp"\n[ system ]\nmembrane\n[ molecules ]\n'
 top+=''.join('Pump_'+str(i)+' 1\n' for i in range(6))+'Pep_0 1\n'
 top+=''.join(l for l in open('raw.top') if l.split() and l.split()[0] in ['POPC','W','NA','CL','NA+','CL-']).replace('NA+','NA').replace('CL-','CL')
 Path('sys.top').write_text(top)
 g=Path('box.gro');g.write_text(g.read_text().replace('NA+','NA ').replace('CL-','CL '))
 os.chdir('..')
if __name__=='__main__':
 pl=atomlines('pump2/pumpCG.pdb')
 Y=xyz(pl)
 q=sum(charge('pump2/Pump_'+str(i)+'.itp') for i in range(6))
 assert q==-10
 axis=groove[-4:].mean(0)-groove[:4].mean(0);axis/=np.linalg.norm(axis)
 c=groove.mean(0)
 cases={}
 for n in seq:
  lines,X=peptide(n)
  for deg in (0,90,180,270):
   cases[n,deg]=(lines,Rotation.from_rotvec(axis*np.radians(deg)).apply(X-c)+c)
 for shift in np.arange(0,20,.25):
  delta=np.array([0,-shift,0])
  if min(cdist(x+delta,Y).min() for _,x in cases.values())>4.4:break
 else:raise ValueError('No common displacement')
 print(seq,axis,delta,len(pl),flush=True)
 with open('placement.csv','w',newline='') as f:
  w=csv.writer(f,lineterminator='\n')
  w.writerow(['run','segment','degrees','shift_y_A','closest_beads_A','pump_beads','segment_beads'])
  for (n,deg),(lines,X) in cases.items():
   w.writerow([n+str(deg),seq[n],deg,-shift,cdist(X+delta,Y).min(),len(pl),len(lines)])
 for (n,deg),(lines,X) in cases.items():build(n,deg,lines,X+delta,pl,Y,q)

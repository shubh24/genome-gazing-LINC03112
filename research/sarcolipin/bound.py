"""Preserve the experimental peptide coordinates without a rotation or offset."""
from build import *
from scipy.spatial.distance import cdist
pl=atomlines('pump2/pumpCG.pdb')
Y=xyz(pl)
pdb=''
for l in atomlines('opm4h1w.pdb'):
 if l[21]=='B' and 7<=int(l[22:26])<=27:
  if l[17:20]=='ILE' and l[12:16].strip()=='CD1':l=l[:12]+' CD '+l[16:]
  pdb+=l
Path('bound').mkdir()
os.chdir('bound')
Path('pep.pdb').write_text(pdb+'TER\nEND\n')
run('martinize2 -f pep.pdb -x pepCG.pdb -o pep.top -ss H -name Pep -ff martini3001 -nter none -cter none -cys none -bonds-fudge 0.95')
assert 'Pep_1' not in Path('pep.top').read_text()
lines=atomlines('pepCG.pdb')
bb=[i for i,l in enumerate(lines) if l[12:16].strip()=='BB']
assert len(bb)==21 and len(lines)==49 and charge('Pep_0.itp')==0
assert ''.join(seq1(lines[i][17:20]) for i in bb)==native
X=xyz(lines)
dist=cdist(Y,X)
ij=np.unravel_index(dist.argmin(),dist.shape)
print('minimum distance_A',dist.min(),pl[ij[0]],lines[ij[1]],flush=True)
print('mapped backbone rmsd from experimental CA_A',np.sqrt(np.mean(np.sum((X[bb]-groove)**2,axis=1))))
assert dist.min()>2.5
os.chdir('..')
# Build an unrotated box in bound, with the same INSANE options.
def box():
 p=X
 q=-10
 os.chdir('bound')
 os.environ['INSANE_SEED']='4925'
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
box()

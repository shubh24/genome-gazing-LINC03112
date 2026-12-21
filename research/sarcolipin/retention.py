"""Separate diagnostic using the measured arrangement at the start."""
import sys
from pathlib import Path
from statistics import mean
from reference import reference,frames,delta,PUMP,SLN,atoms,save,np,seq1
from verify_runs import verify

root=Path(sys.argv[1])
d=root/'bound'
checks=verify(d)
pairs,_,_,protein=reference(root/'4h1w.pdb')
pump=atoms(root/'pump2'/'pumpCG.pdb')
pep=atoms(d/'pepCG.pdb')
def indices(lines,nums,seq,offset=0):
    bb=[k for k,l in enumerate(lines) if l[12:16].strip()=='BB']
    assert ''.join(seq1(lines[k][17:20]) for k in bb)==seq
    return dict(zip(nums,[k+offset for k in bb],strict=True))
p=indices(pump,PUMP,protein)
q=indices(pep,range(7,28),SLN,len(pump))
pi=[p[i] for i,j in pairs]
qi=[q[j] for i,j in pairs]
rows=[]
for name,t,x,box in frames(d,len(pump)+len(pep)):
    hit=np.linalg.norm(delta(x[pi]-x[qi],box),axis=1)<=.8
    rows.append((name,t,int(hit.sum())))
save('retention','stage ps recovered_pairs',rows)
save('retention_checks','run minimization_warnings eq_frames md_frames mean_md_temperature_K mean_md_pressure_bar',[checks])
assert len(rows)==144
print(checks)
print('box, min, end of preparation, end of run',rows[0],rows[1],rows[42],rows[-1])
print('Fraction in second half',mean(v[-1] for v in rows[-51:])/28)

"""Read the saved GROMACS files without changing the original directory."""
import sys, csv, hashlib
from pathlib import Path
import numpy as np
from mdtraj.formats import XTCTrajectoryFile

root=Path(sys.argv[1])
for row in (root/'SHA256SUMS').read_text().splitlines():
    digest,name=row.split()
    assert hashlib.sha256((root/name).read_bytes()).hexdigest()==digest, name
site={93,96,97,100,104,796,797,800,801,804,805,935,938,939,942,946,951,952}
starts=dict(zip("ABCDEF",[52,250,745,829,892,1013]))
def atoms(p):
    return [l for l in p.read_text().splitlines() if l.startswith('ATOM')]
ids=np.array([starts[l[21]]+int(l[22:26])-1 for l in atoms(root/'pump2/pumpCG.pdb')])
assert len(ids)==837 and len(set(ids))==358 and site<=set(ids)
sel=np.isin(ids,list(site))
def measure(x,box):
    assert not np.any(box[3:])
    box=box[:3]
    delta=x[:len(ids)][sel,None,:]-x[None,len(ids):,:]
    delta-=box*np.rint(delta/box)
    ds=np.linalg.norm(delta,axis=2).min(axis=1)
    return [len(set(ids[sel][ds<q])) for q in (.50,.60,.70,.80)]
def trajectory(d,step):
    with XTCTrajectoryFile(str(d/(step+'.xtc')),'r') as f:
        x,t,steps,b=f.read()
    return [(round(float(time),3),measure(coord,box.diagonal())) for coord,time,box in zip(x,t,b)]
with open('stages.csv','w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['run','stage','ps','site_n_05','site_n_06','site_n_07','site_n_08'])
    saved=list(csv.DictReader(open('contacts.csv')))
    for r in csv.DictReader(open('summary.csv')):
        run=r['run']
        d=root/run
        n=len(ids)+len(atoms(d/'pepCG.pdb'))
        for step in ('box','min'):
            lines=(d/(step+'.gro')).read_text().splitlines()
            x=np.array([list(map(float,l[20:44].split())) for l in lines[2:2+n]])
            w.writerow([run,step,'',*measure(x,np.array(lines[-1].split(),float))])
        eq=trajectory(d,'eq')
        assert len(eq)==41
        for time,counts in eq:
            w.writerow([run,'eq',time,*counts])
        prod=trajectory(d,'md')
        old=[(float(v['ps']),[int(v['site_n_0'+str(k)]) for k in range(5,9)]) for v in saved if v['run']==run]
        assert prod==old,run
        print(run,'first contact in preparation (ps)',next((t for t,c in eq if c[1]),None),'at handoff',eq[-1][1][1],prod[0][1][1])

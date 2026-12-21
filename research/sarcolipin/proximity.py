"""Compare simple proximity with recovery of the correct residue pairs."""
import csv,sys
from pathlib import Path
import numpy as np
from mdtraj.formats import XTCTrajectoryFile

root=Path(sys.argv[1])
def atoms(p):
    return [r for r in p.read_text().splitlines() if r.startswith('ATOM')]
def number(row):
    start=[52,86,251,746,830,893]['ABCDEF'.index(row[21])]
    return start+int(row[22:26])-1

pump=atoms(root/'pump2'/'pumpCG.pdb')
ids=np.array([number(r) for r in pump])
bb={number(r):i for i,r in enumerate(pump) if r[12:16].strip()=='BB'}
assert len(bb)==329
ref=list(csv.DictReader(open('structures.csv')))
pairs=[(int(r['pump']),int(r['peptide'])) for r in ref if int(r['in_4h1w'])]
shared=[int(r['in_3w5a'])==1 for r in ref if int(r['in_4h1w'])]
site=set(i for i,j in pairs)
assert len(pairs)==28 and len(site)==18 and sum(shared)==20
sel=np.isin(ids,sorted(site))
site_ids=ids[sel]
def count(d):
    peptide=atoms(d/'pepCG.pdb')
    pb={int(r[22:26])+6:i for i,r in enumerate(peptide) if r[12:16].strip()=='BB'}
    assert set(pb)==set(range(7,28))
    pi=[bb[i] for i,j in pairs]
    qi=[len(pump)+pb[j] for i,j in pairs]
    with XTCTrajectoryFile(str(d/'md.xtc'),'r') as f:
        x,t,_,box=f.read()
    assert len(x)==101 and np.allclose(t,np.arange(101)*10)
    result=[]
    for time,coords,b in zip(t,x,box):
        xyz=coords.astype(float)
        def distance(delta):
            z=b.diagonal().astype(float)
            return np.linalg.norm(delta-z*np.rint(delta/z),axis=-1)
        near=distance(xyz[:len(pump)][sel,None,:]-xyz[None,len(pump):,:]).min(axis=1)<.6
        match=distance(xyz[pi]-xyz[qi])<=.80
        result.append((d.name,int(round(time)),len(set(site_ids[near])),int(match.sum()),int(match[shared].sum())))
    return result

if __name__=='__main__':
    with open('proximity.csv','w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow('run ps site_positions_near_18 correct_pairs_28 shared_pairs_20'.split())
        for angle in (0,90,180,270):
            for kind in ('sln','scr'):
                data=count(root/(kind+str(angle)))
                w.writerows(data)
                print(data[0][0],np.round(np.array([v[2:] for v in data[50:]]).mean(0),2))

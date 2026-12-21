"""Apply the same contact definition to two experimental structures."""
import csv
import hashlib
import math
import sys
from pathlib import Path

def read(file, chains, pump, peptide):
    atoms={ch:{} for ch in chains}
    for line in file.read_text().splitlines():
        if not line.startswith("ATOM  ") or line[12:16].strip()!='CA':
            continue
        ch=line[21]
        if ch not in atoms:
            continue
        i=int(line[22:26])
        assert i not in atoms[ch]
        atoms[ch][i]=(line[17:20],tuple(float(line[j:j+8]) for j in (30,38,46)))
    def distances(chain):
        return {(i,j):math.dist(x,y)/10 for i,(_,x) in atoms[chain].items()
                for j,(_,y) in atoms[peptide].items() if 8<=j<=26}
    dist=distances(pump)
    for ch in chains:
        if ch not in (pump,peptide):
            assert min(distances(ch).values())>.8
    return dist,atoms[pump],atoms[peptide]

folder=Path(sys.argv[1])
first=folder/'4h1w.pdb'
other=folder/'3w5a.pdb'
d1,a,b=read(first,'AB','A','B')
d2,x,y=read(other,'ABC','B','C')
def hits(d):
    return {pair for pair,r in d.items() if r<=.8}
p1,p2=hits(d1),hits(d2)
assert len(p1)==28
pairs=sorted(p1|p2)
with open('structures.csv','w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('pump pump_aa peptide peptide_aa nm_4h1w nm_3w5a in_4h1w in_3w5a'.split())
    for i,j in pairs:
        assert a[i][0]==x[i][0] and b[j][0]==y[j][0]
        w.writerow([i,a[i][0],j,b[j][0],round(d1[i,j],7),round(d2[i,j],7),
                    int((i,j) in p1),int((i,j) in p2)])
with open('structures.sha256','w') as f:
    for p in (first,other):
        print(hashlib.sha256(p.read_bytes()).hexdigest(),p.name,sep='  ',file=f)
print('4H1W, 3W5A, common:',len(p1),len(p2),len(p1&p2))

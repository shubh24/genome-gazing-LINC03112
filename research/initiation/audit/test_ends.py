"""Recount 5' positions from six complete GSE180240 files, without estimating tails."""
import csv, sys
from collections import Counter
from pathlib import Path

root=Path(sys.argv[1])
runs=['SRR191650'+str(i) for i in range(65,71)]
assert all((root/(r+'.hits')).is_file() for r in runs)
loc={}
for line in (root/'locations.tsv').open():
    seq,n,x,y=line.split()
    if int(n)==1:
        loc[seq]=int(x),int(y)
tr=str.maketrans('ACGT','TGCA')
anchors={}
for i,line in enumerate((root/'refs.tsv').open()):
    gene,z,seq=line.split()
    assert (i==0)==(gene=='LINC03112')
    if not i:
        assert int(z)==457 and all(seq[int(z)+p:int(z)+p+3]=='ATG' for p in (0,-106,-339))
    for j in range(len(seq)-20):
        word=seq[j:j+21]
        if word not in loc:continue
        a,b=loc[word]
        c,d=loc[word.translate(tr)[::-1]]
        if ((a+c==0 and b+d==1) if i else (a+c in (1,2) and b+d==0)):
            assert word not in anchors
            anchors[word]=(i,j-int(z),seq[j:j+27])
assert i==1154
peaks=[]
phases=[]
checks=[]
distributions=[]
for run in runs:
    counts={k:Counter() for k in (21,24,27)}
    path=root/(run+'.hits')
    with path.open() as f:
        for row in f:
            kind,idx,read=row.split()
            match=anchors.get(read[3:24])
            if match is None:continue
            gene,p,reference=match
            for k in counts:
                if read[3:3+k]==reference[:k]: counts[k][gene,p]+=1
    for k,evidence in counts.items():
        for (g,p),n in sorted(evidence.items()):
            if not g:distributions.append([run,k,p,n])
        for unit in ('positions','reads'):
            # Use odd-numbered controls for calibration and even-numbered controls to test it.
            train=Counter();held=Counter();target=Counter()
            for (g,p),n in evidence.items():
                store=target if not g else (train if g%2 else held)
                store[p]+=n if unit=='reads' else 1
            off=min(range(10,16),key=lambda d:(-train[-d],abs(d-12),d))
            trainphase=[sum(v for p,v in train.items() if 32<=p<=170 and p%3==j) for j in range(3)]
            main=trainphase.index(max(trainphase))
            phaseoff=min(range(9,17),key=lambda d:((main+d)%3!=0,abs(d-off),d))
            heldphase=[sum(v for p,v in held.items() if 32<=p<=170 and p%3==j) for j in range(3)]
            usable=(sum(heldphase)>=100 and 2*heldphase[main]>=sum(heldphase))
            window=lambda base,data:sum(data[p] for p in range(base-2,base+3))
            checks.append([run,k,unit,off,train[-off],held[-off],window(-off,held),sum(held.values()),phaseoff,heldphase[main],sum(heldphase),int(usable)])
            v=[sum(n for p,n in target.items() if 9<=p+phaseoff<=103 and (p+phaseoff)%3==f) for f in (0,2,1)]
            phases.append([run,k,unit,int(usable),*v,sum(v)])
            for method,distance in [('control',off),('fixed12',12),('fixed13',13)]:
                for label,base in [('A',0),('B',-106),('earlier',-339)]:
                    center=base-distance
                    flank=sum(target[p] for p in range(center-12,center+13) if abs(p-center)>2)
                    peaks.append([run,k,unit,method,distance,label,target[center],window(center,target),flank])
def write(name,header,rows):
    with open(name+'.csv','w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(header.split())
        w.writerows(rows)
write('offsets','run length count offset training_peak held_peak held_near held_all phase_offset held_phase held_interior phase_pass',checks)
write('peaks','run length count method offset start exact near flank',peaks)
write('frames','run length count phase_pass A B other total',phases)
write('beginnings','run length left reads',distributions)

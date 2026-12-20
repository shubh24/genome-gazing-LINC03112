"""Compare each fixed 30-base interval with the same interval in controls."""
from pathlib import Path
from collections import Counter
from statistics import mean,median
import csv,sys
from count import rc,target
from summarize import groups,rate
D=Path(__file__).resolve().parent
lookup = {}
for i in range(100):
    w=target[i:i+30]
    lookup[w]=lookup[rc(w)]=i+1
assert len(lookup)==200
def compute(row,dirs):
    p,=[d/(row['run']+'.pairs') for d in dirs if (d/(row['run']+'.pairs')).is_file()]
    counter=Counter()
    hits=0
    for line in p.open():
        seq=line.split()[2]
        matches={lookup.get(seq[i:i+30]) for j in (0,150) for i in range(j,j+121)}
        matches.discard(None)
        if matches:
            hits+=1
            counter.update(matches)
    assert hits==int(row['A30'])
    return {**row,**{i:counter[i] for i in range(1,101)}}
def summarize(rows):
    for name in groups:
        block=[r for r in rows if r['group']==name]
        if not block: continue
        ctrl,mut=([r for r in block if r['condition']==cond] for cond in ('control','mutant'))
        assert len(ctrl)==len(mut)==(3 if name=='Kdm2b_hippocampus' else 2)
        for i in range(1,101):
            a,b=[mean(rate(r,i) for r in arm) for arm in (ctrl,mut)]
            yield [name,i,i+29,round(a,4),round(b,4),round(b/a,6) if a else '']
def save(name,header,data):
    with (D/name).open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(header)
        w.writerows(data)
if __name__=='__main__':
    dirs=list(map(Path,sys.argv[1:]))
    rows=[compute(r,dirs) for r in csv.DictReader((D/'counts.csv').open())]
    assert len(rows)==18
    save('window_counts.csv',['run',*range(1,101)],[[r['run'],*[r[i] for i in range(1,101)]] for r in rows])
    results=list(summarize(rows))
    save('windows.csv',['group','first','last','control_per100M','mutant_per100M','ratio'],results)
    for name in groups:
        v=[row[-1] for row in results if row[0]==name]
        print(name,min(v),median(v),max(v),sum(x>1 for x in v))

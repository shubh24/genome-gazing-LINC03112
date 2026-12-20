"""Check positional coverage and read orientation of matches to the 129 bases."""
from pathlib import Path
import sys, csv, statistics
from collections import Counter
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D/'../gse222464'))
import count
folder=Path(sys.argv[1])
samples=list(csv.DictReader(open(D/'samples.csv')))
target=count.target
assert len(target)==129
lookup={target[i:i+30]:i for i in range(100)}
assert len(lookup)==100
assert not set(lookup).intersection(count.rc(k) for k in lookup)
def support(sample):
    run=sample['run']
    summary=count.analyze(folder,run)
    depth=Counter()
    orient=Counter()
    strings=set()
    for line in (folder/(run+'.pairs')).open():
        spot,_,s=line.split()
        covered=set()
        directions=set()
        for m,mate in enumerate((s[:150],s[150:]),1):
            for strand,read in [('+',mate),('-',count.rc(mate))]:
                for j in range(121):
                    start=lookup.get(read[j:j+30])
                    if start is None:continue
                    covered.update(range(start,start+30))
                    directions.add((m,strand))
        if not covered:continue
        strings.add(s)
        depth.update(covered)
        # The plus sign refers to the order of the bases in window.txt.
        # If mate 1 is forward or mate 2 reverse, count the pair as FR.
        evidence={'FR' if d in [(1,'+'),(2,'-')] else 'RF' for d in directions}
        orient.update([next(iter(evidence)) if len(evidence)==1 else 'ambiguous'])
    assert len(strings)==summary['distinct'] and sum(orient.values())==summary['A30']
    assert len(depth)==summary['covered']
    base=[depth[i] for i in range(129)]
    info=[run,sample['tissue'],sample['group']]
    return (info+[summary['A30'],orient['FR'],orient['RF'],orient['ambiguous'],len(depth),
                  min(base),statistics.median(base),max(base)] +
                 [statistics.median(base[j:j+43]) for j in (0,43,86)],info+base)
if __name__=='__main__':
    rows=[support(sample) for sample in samples if (folder/(sample['run']+'.stats.json')).exists()]
    if len(rows)<14:
        for row,_ in rows:print(row)
        raise SystemExit('Incomplete. No tables written.')
    with open(D/'support.csv','w',newline='') as f,open(D/'depth.csv','w',newline='') as g:
        w=csv.writer(f,lineterminator='\n')
        v=csv.writer(g,lineterminator='\n')
        w.writerow('run tissue group A30 FR RF ambiguous covered min median max med1_43 med44_86 med87_129'.split())
        v.writerow(['run','tissue','group',*range(1,130)])
        for summary,depth in rows:
            w.writerow(summary)
            v.writerow(depth)

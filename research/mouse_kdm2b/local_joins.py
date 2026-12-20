"""Explore mouse splice sites. Look for evidence that a local intron crosses the target."""
from pathlib import Path
import sys, csv
from collections import Counter, defaultdict
D = Path(__file__).resolve().parent
sys.path.insert(0,str(D/'../gse222464'))
import count
g,rc = count.g,count.rc
samples = list(csv.DictReader(open(D/'samples.csv')))
previous = {(int(row['first_exon_end'])-492540, int(row['second_exon_start'])-492541)
            for row in csv.DictReader(open(D/'../mouse/mouse_joins.csv'))}
prefix,suffix = defaultdict(list),defaultdict(list)
def register(p,index,left):
    # Extend repeated arms until they have one location in the reference window.
    for k in range(21,130):
        arm=g[p-k:p] if left else g[p:p+k]
        if len(arm)<k:break
        if g.find(arm)==g.rfind(arm) and len(set(arm))>=3:
            seed=arm[-21:] if left else arm[:21]
            index[seed].append((p-3000,arm))
            break
for p in range(21,len(g)-20):
    if g[p:p+2]=='GT':register(p,prefix,True)
    if g[p-2:p]=='AG':register(p,suffix,False)
def joins(t):
    for j in range(21,len(t)-20):
        left=prefix.get(t[j-21:j])
        if not left:continue
        right=suffix.get(t[j:j+21])
        if not right:continue
        for a,u in left:
            if not t[:j].endswith(u):continue
            for b,v in right:
                if b-a>=20 and t[j:].startswith(v) and u+v not in g:
                    yield a,b
def scan(row,folder):
    run=row['run']
    hit=Counter()
    with_recipe=Counter()
    distinct=defaultdict(set)
    for line in (folder/(run+'.pairs')).open():
        i,flag,s=line.split()
        t,u=s[:150],s[150:]
        hits=set(j for mate in [t,u,rc(t),rc(u)] for j in joins(mate))
        if not hits:continue
        hit.update(hits)
        for j in hits:distinct[j].add(s)
        if 'A30' in count.measure(s)[0]:with_recipe.update(hits)
    for a,b in sorted(hit.keys()|previous|{(172,470)}):
        k=(a,b)
        yield [run,row['tissue'],row['group'],492540+a,492541+b,
               int(k in previous),int(a<129 and b>0),hit[k],len(distinct[k]),with_recipe[k]]
if __name__=='__main__':
    folder=Path(sys.argv[1])
    rows=[r for sample in samples if (folder/(sample['run']+'.stats.json')).exists() for r in scan(sample,folder)]
    if len(set(r[0] for r in rows))!=14:
        for row in rows:print(*row)
        raise SystemExit('Incomplete. No table written.')
    with open(D/'local_joins.csv','w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow('run tissue group donor_last acceptor_first previous crosses_target pairs distinct A30_same_pair'.split())
        w.writerows(rows)

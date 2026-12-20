"""Recalculate paired organoid comparisons after research/neural/coverage.py."""
from pathlib import Path
import csv, sys, statistics as st, collections
base=Path(sys.argv[1] if len(sys.argv)>1 else '../neural')
with (base/'coverage_runs.csv').open() as f:
    runs=[x for x in csv.DictReader(f) if x['study']=='SRP047194']
assert len(runs)==len({r['run'] for r in runs})==48
with (base/'coverage_units.csv').open() as f:
    data={(x['unit'],int(x['stage'])):x for x in csv.DictReader(f) if x['study']=='SRP047194'}
assert len(data)==29
def donors(stage):
    return {u for u,d in data if d==stage}
with open('organoids.csv','w',newline='') as out:
    w=csv.writer(out)
    w.writerow('day_a day_b subset metric donors up same down median_a median_b median_paired_fold'.split())
    for a,b in ((0,11),(11,31),(0,31)):
        both=donors(a)&donors(b)
        for label,g in [('paired',both),('all_three',both&donors(0))]:
            if label=='all_three' and g==both: continue
            for metric in ('recipe','shared','ratio','ratio_600','alternate','adjacent','intron'):
                pairs=[(float(data[u,a][metric]),float(data[u,b][metric])) for u in sorted(g)]
                summary=[round(st.median(z),4) for z in zip(*pairs)]
                fold=round(st.median(y/x for x,y in pairs),4) if all(x for x,y in pairs) else ''
                w.writerow([a,b,label,metric,len(g),sum(y>x for x,y in pairs),sum(y==x for x,y in pairs),sum(y<x for x,y in pairs),*summary,fold])
# The publication used 45 samples. Test every possible exclusion of three runs.
from itertools import combinations
raw=[((r['unit'],int(r['stage'])),float(r['total']),float(r['recipe'])) for r in runs]
totals=collections.defaultdict(lambda:(0,0))
for k,n,c in raw:
    s,t=totals[k]
    totals[k]=(s+n,t+c)
dist=collections.Counter()
for excluded in combinations(raw,3):
    left=totals.copy()
    for k,n,c in excluded:
        s,t=left[k]
        left[k]=(s-n,t-c)
    for a,b in [(0,11),(11,31)]:
        signs=[]
        for u in donors(a)&donors(b):
            s,t=left[u,a]
            n,c=left[u,b]
            if s and n:
                signs.append(c*s-t*n)
        dist[a,b,len(signs),sum(z>0 for z in signs),sum(z<0 for z in signs)]+=1
with open('sensitivity.csv','w',newline='') as out:
    w=csv.writer(out)
    w.writerow('day_a day_b paired_donors up down exclusion_sets'.split())
    for k,v in sorted(dist.items()):
        w.writerow([*k,v])

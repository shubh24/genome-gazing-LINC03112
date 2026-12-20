"""Describe separate contrasts. Every library gets the same weight."""
import csv
from itertools import combinations
from pathlib import Path
from statistics import mean

D = Path(__file__).resolve().parent
groups = ['Rnf2_hippocampus','Kdm2b_hippocampus','Kdm2b_cortex','Kdm2b_neurosphere']
metrics = 'A30 A40 A60 A90 A129 distinct A_join A_downstream middle late join1 join2 first21 A_first21 A129_first21 upstream intron'.split()

def rate(row, metric):
    return 1e8 * int(row[metric]) / int(row['pairs'])

def ratio(m,c):
    return round(m/c,6) if c else ''

def contrasts(rows):
    for group in groups:
        block = [r for r in rows if r['group']==group]
        ctrl = [r for r in block if r['condition']=='control']
        mut = [r for r in block if r['condition']=='mutant']
        assert len(ctrl)==len(mut)==(3 if group=='Kdm2b_hippocampus' else 2)
        for key in metrics:
            c,m = [[rate(r,key) for r in arm] for arm in (ctrl,mut)]
            rates = c + m
            # Enumerate the equally sized splits, including the observed split.
            delta = abs(mean(c)-mean(m))
            null = [abs(mean(rates[i] for i in s)-mean(rates[i] for i in range(len(rates)) if i not in s))
                    for s in combinations(range(len(rates)),len(c))]
            omit = [ratio(mean(m),mean(c[:i]+c[i+1:])) for i in range(len(c))]
            omit += [ratio(mean(m[:i]+m[i+1:]),mean(c)) for i in range(len(m))]
            yield dict(group=group,metric=key,n_each=len(c),
                       control_hits=sum(int(r[key]) for r in ctrl),mutant_hits=sum(int(r[key]) for r in mut),
                       control_pairs=sum(int(r['pairs']) for r in ctrl),mutant_pairs=sum(int(r['pairs']) for r in mut),
                       control_per100M=round(mean(c),4),mutant_per100M=round(mean(m),4),
                       ratio=ratio(mean(m),mean(c)),
                       omit_one_min=min(omit) if '' not in omit else '',omit_one_max=max(omit) if '' not in omit else '',
                       splits_at_least_as_extreme=sum(x>=delta-1e-9 for x in null),splits=len(null))

if __name__=='__main__':
    with (D/'counts.csv').open() as f:
        data=list(csv.DictReader(f))
    assert len(data)==len({r['run'] for r in data})==18
    out=list(contrasts(data))
    with (D/'summary.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,list(out[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(out)
    for r in out:
        if r['metric']=='A30': print(*r.values())

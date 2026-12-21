"""Paired RNA comparisons. Input is the output directory of research/neural/coverage.py."""
from collections import Counter, defaultdict
from statistics import median
from fractions import Fraction
from pathlib import Path
import csv,json,sys

root=Path(sys.argv[1])
studies={'SRP056822':'GSE67528','SRP124299':'GSE106589','SRP047194':'GSE61476'}
# Zero-based half-open GRCh38 coordinates. The direction of RNA is toward lower numbers.
regions={'A':(2584025,2584154),'shared':(2566028,2567292),'shared600':(2566692,2567292),
         'after':(2583856,2584025),'before':(2584154,2584260),'B_start_side':(2584187,2584260)}
prior={'A':'recipe','shared':'shared','shared600':'shared600','after':'adjacent'}
groups=defaultdict(Counter)
seen=set()
runs=Counter()
for line in csv.DictReader((root/'coverage_runs.csv').open()):
    if line['study'] not in studies:
        continue
    study=studies[line['study']]
    name=line['run']
    assert name not in seen
    seen.add(name)
    data=json.loads((root/'coverage'/(name+'.json')).read_text())
    assert line['study']+'_'+name in data['url']
    assert data['total']==int(line['total']) and data['total']>0
    v=Counter(total=data['total'])
    for k,(left,right) in regions.items():
        v[k]=sum(max(0,min(right,b)-max(left,a))*n
                 for chrom in ('chrX','chrY') for a,b,n in data[chrom])
    for k,source in prior.items():
        assert v[k]==float(line[source])
    assert all(int(c)==c for c in v.values())
    v=Counter({k:int(c) for k,c in v.items()})
    groups[study,line['unit'],line['stage']].update(v)
    runs[study,line['stage']]+=1

def by_study(study,stage):
    return {unit:v for (s,unit,t),v in groups.items() if (study,stage)==(s,t)}

def write(name,header,lines):
    with open(name+'.csv','w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(header.split())
        w.writerows(lines)

assert len(seen)==186
write('samples','study stage runs groups',[[s,t,n,len(by_study(s,t))] for (s,t),n in sorted(runs.items())])
rows=[]
for s,a,b,n in [('GSE67528','iPSC','Neuron',12),('GSE67528','iPSC','NPC',12),
                ('GSE67528','NPC','Neuron',12),('GSE106589','NPC','Neuron',18),
                ('GSE61476','0','11',5),('GSE61476','11','31',12),('GSE61476','0','31',5)]:
    x,y=by_study(s,a),by_study(s,b)
    units=sorted(x.keys() & y.keys())
    assert len(units)==n
    for k,den in ([(k,'total') for k in regions]+[('A',k) for k in regions if k!='A']):
        vals=[]
        for u in units:
            # Region lengths cancel in fold changes. No pseudocounts.
            if min(x[u][k],x[u][den],y[u][den])>0:
                vals.append(Fraction(y[u][k]*x[u][den],x[u][k]*y[u][den]))
        fmt=lambda z:round(float(z),4)
        omit=[median(vals[:i]+vals[i+1:]) for i in range(len(vals))]
        rows.append([s,a,b,k,den,len(units),len(vals),sum(v>1 for v in vals),sum(v==1 for v in vals),
                     sum(v>=2 for v in vals),fmt(median(vals)),fmt(min(omit)),fmt(max(omit))])
write('changes','study start end numerator denominator paired eligible up tied at_least_double median_fold omit_one_min omit_one_max',rows)

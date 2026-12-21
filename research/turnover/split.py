"""Indirect comparison of intervening and retained RNA. No lifetime estimates."""
from pathlib import Path
import csv,hashlib,json,sys,gzip,re
from collections import Counter,defaultdict
from statistics import median
from fractions import Fraction

cache=Path(sys.argv[1])
gtf=Path(sys.argv[2])
assert hashlib.sha256(gtf.read_bytes()).hexdigest()=='df11938c66d2b39f8ebbdb5f1720919321f9cf9d58f02b019753f6a24ca3db24'
# Intersect the introns from the two atlas records. Coordinates are zero-based and half-open.
lo,hi=2567292,2583843
mid=(lo+hi)//2
# Additional unassigned interval in the poly(A) site tables. Include both bounds.
mask={(2576062,2576094)}
with gzip.open(gtf,'rt') as f:
    for line in f:
        if not line.startswith(('chrX\t','chrY\t')):
            continue
        _,_,kind,x,y,_,strand,_,meta=line.split('\t')
        x,y=int(x)-1,int(y)
        if x>=hi+500:
            continue
        if y<=lo-500:
            continue
        if kind=='exon' or (kind=='gene' and 'gene_name "LINC03112"' not in meta):
            mask.add((x,y))

assert (2570010,2570166) in mask and (2583663,2606031) in mask

def segments(pad):
    spans=[]
    left=lo
    for x,y in sorted(mask):
        right=min(x-pad,hi)
        if left<right:
            spans.append((left,right))
        left=max(left,y+pad)
    if left<hi:
        spans.append((left,hi))
    return spans

def write(name,header,rows):
    with open(name+'.csv','w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(header.split())
        w.writerows(rows)

regions={'A':[(2584025,2584154)],'shared':[(2566028,2567292)]}
seg=[]
for p in (0,150,500):
    spans=regions['i'+str(p)]=segments(p)
    seg.extend([[p,x,y,y-x] for x,y in spans])
    if p==150:
        regions['low']=[(x,min(y,mid)) for x,y in spans if x<mid]
        regions['high']=[(max(x,mid),y) for x,y in spans if y>mid]
write('intervals','padding start0 end0 bases',seg)
groups=defaultdict(Counter)
studies={'SRP056822':'GSE67528','SRP124299':'GSE106589','SRP047194':'GSE61476'}
runs=Counter()
seen=set()
with (cache/'coverage_runs.csv').open() as f:
    for r in csv.DictReader(f):
        if r['study'] not in studies:
            continue
        study=studies[r['study']]
        assert r['run'] not in seen
        seen.add(r['run'])
        runs[study]+=1
        data=json.loads((cache/'coverage'/(r['run']+'.json')).read_text())
        assert r['study']+'_'+r['run'] in data['url'] and data['total']==int(r['total'])>0
        counts=Counter(total=data['total'])
        for k,spans in regions.items():
            n=sum(max(0,min(b,y)-max(a,x))*c for ch in ('chrX','chrY')
                  for a,b,c in data[ch] for x,y in spans)
            assert n==int(n)
            counts[k]=int(n)
        assert counts['A']==float(r['recipe']) and counts['shared']==float(r['shared'])
        assert counts['low']+counts['high']==counts['i150']
        groups[study,r['unit'],r['stage']].update(counts)
assert runs=={'GSE67528':63,'GSE106589':75,'GSE61476':48}
def subset(study,stage):
    return {u:v for (s,u,t),v in groups.items() if s==study and t==stage}
def fmt(x):
    return round(float(x),4)
def med(v):
    return fmt(median(v)) if v else ''
summary=[]
for study,start,end,n in [('GSE67528','NPC','Neuron',12),('GSE106589','NPC','Neuron',18),
                           ('GSE67528','iPSC','Neuron',12),('GSE67528','iPSC','NPC',12),
                           ('GSE61476','0','11',5),('GSE61476','11','31',12)]:
    left,right=subset(study,start),subset(study,end)
    units=sorted(left.keys() & right.keys())
    assert len(units)==n
    for region,threshold in [('i150',500),('i0',500),('i500',500),('i150',0),('i150',1000)]:
        usable=[u for u in units if min(left[u][region],right[u][region])>=threshold]
        for k,d in [(region,'total'),('low','total'),('high','total'),('A','total'),('shared','total'),('A',region),('shared',region)]:
            if k in ['low','high'] and (threshold!=500 or region!='i150'):
                continue
            vals=[]
            for u in usable:
                a,b=left[u],right[u]
                if min(a[k],a[d],b[d])>0:
                    vals.append(Fraction(b[k]*a[d],b[d]*a[k]))
            omit=[median(vals[:i]+vals[i+1:]) for i in range(len(vals))] if len(vals)>1 else []
            summary.append([study,start,end,region,threshold,k,d,n,len(usable),len(vals),sum(x>1 for x in vals),sum(x==1 for x in vals),med(vals),
                            fmt(min(omit)) if omit else '',fmt(max(omit)) if omit else ''])
write('changes','study start end mask min_bases numerator denominator paired pass_bases eligible up tie median_fold omit_min omit_max',summary)
counts=[]
for study,stage in sorted({(s,t) for s,_,t in groups}):
    vals=list(subset(study,stage).values())
    for k in regions:
        length=sum(b-a for a,b in regions[k])
        freq=[1e9*v[k]/v['total']/length for v in vals]
        counts.append([study,stage,k,length,len(vals),sum(v[k] for v in vals),median(v[k] for v in vals),med(freq)])
write('totals','study stage interval length groups aligned_base_sum median_aligned_bases median_per_base_billion',counts)

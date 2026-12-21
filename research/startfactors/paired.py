"""Compare gene RNA with the two local RNA measures in the E055 groups."""
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median,mean
import csv,gzip,math,random,sys,hashlib
from inputs import models,projects,save,rows,checks

root=Path(sys.argv[1])
neural=Path(sys.argv[2])
data,dist=models(root)
save('genes','protein category GeneID transcript chrom start strand',data.values())
save('peaks','protein category site coordinate experiment file start0 end distance',sorted(dist))
fields=['mane.gz','GSE67528.gz','GSE106589.gz','SRP056822.tsv','SRP124299.tsv']
save('hashes','file sha256',[[k,hashlib.sha256((root/k).read_bytes()).hexdigest()] for k in fields])

def readtsv(p):
    with open(p) as f:
        yield from csv.DictReader(f,delimiter='\t')

def ranks(xs):
    r=[sum(x<y for x in xs)+sum(x==y for x in xs)/2-len(xs)/2 for y in xs]
    norm=math.sqrt(sum(x*x for x in r))
    return [x/norm for x in r] if norm else None

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def frac(a,b):
    return a/b if b>0 else None

def ratio(rec,shared):
    assert rec>0 and shared>0
    return rec/shared

samples=rows(neural/'coverage_runs.csv')
screen={x['run']:x for x in readtsv(neural/'screen.tsv') if x['study'] in projects}
lookup={v[2]:k for k,v in data.items()}
summary=[]
allhits={}
extra={}
sensitivity=[]
correlations=[]
for series,accession in projects.items():
    aliases={x['run_accession']:x['sample_alias'] for x in readtsv(root/(series+'.tsv'))}
    groups=defaultdict(list)
    cov=defaultdict(Counter)
    for x in samples:
        if x['study']!=series or x['stage'] not in ['NPC','Neuron']:continue
        key=x['unit'],x['stage']
        groups[key].append(aliases[x['run']])
        r=screen[x['run']]
        assert r['study']==series
        cov[key].update({k:float(x[k]) for k in ['recipe','shared','total']})
        cov[key].update({k:int(r[k]) for k in ['marker','all']})
    units=sorted({k for k,stage in groups})
    n=len(units)
    assert len(groups)==n*2
    assert (n,sum(map(len,groups.values())))==((12,42) if series=='SRP056822' else (18,75))
    relative,delta=[],[]
    for u in units:
        x,y=cov[u,'NPC'],cov[u,'Neuron']
        assert min(x['all'],y['all'])>=5
        delta.append(y['marker']/y['all']-x['marker']/x['all'])
        relative.append(ratio(y['recipe'],y['shared'])/ratio(x['recipe'],x['shared']))
    assert sum(x>0 for x in delta)==(8 if n==12 else 15)
    assert round(median(relative),4)==(1.1902 if n==12 else 1.3100)
    print(accession,'paired units',n,'join increased',sum(x>0 for x in delta),'median ratio',round(median(relative),4))
    allhits[accession]={}
    extra[accession]={}
    relrank=ranks(relative)
    controls={}
    candidate={}
    with gzip.open(root/(accession+'.gz'),'rt') as f:
        f=csv.reader(f,delimiter='\t')
        head=next(f)
        assert len(head)==len(set(head)) and head[0]=='GeneID'
        cols=[([head.index(alias) for alias in groups[u,'NPC']],[head.index(alias) for alias in groups[u,'Neuron']]) for u in units]
        for row in f:
            geneid=row[0]
            def block(indexes):return sum(float(row[i]) for i in indexes)/len(indexes)
            pairs=[(block(ix),block(iy)) for ix,iy in cols]
            a,b=zip(*pairs)
            up=sum(y>x for x,y in pairs)
            down=sum(y<x for x,y in pairs)
            direction='up' if up*3>=2*n else 'down' if down*3>=2*n else 'mixed'
            if min(median(a),median(b))>=1:
                allhits[accession][geneid]=direction
                if min(a)>0:
                    fg=[y/x for x,y in pairs]
                    rank=ranks(fg)
                    if rank:extra[accession][geneid]=(up,dot(relrank,rank))
            if geneid not in lookup:continue
            gene=lookup[geneid]
            positive=[y/x for x,y in pairs if x>0]
            summary.append([accession,gene,n,up,down,direction,round(median(a),4),round(median(b),4),len(positive),round(median(positive),4) if positive else ''])
            if gene in checks and len(positive)==n:
                controls[gene]=ranks(positive)
            if gene not in checks:
                assert len(positive)==n
                candidate[gene]=ranks(positive)
    assert len(candidate)==len(data)-len(checks)
    for label,measure in [('relative',relative),('join',delta)]:
        # Post-selection sensitivity to one cell-state marker at a time.
        xx=candidate['MXI1']
        yy=ranks(measure)
        for gene,z in sorted(controls.items()):
            a,b,c=dot(xx,yy),dot(xx,z),dot(yy,z)
            val=(a-b*c)/math.sqrt((1-b*b)*(1-c*c))
            sensitivity.append([accession,label,gene,round(a,4),round(b,4),round(c,4),round(val,4)])

        r=ranks(measure)
        corr={g:dot(r,x) for g,x in candidate.items()}
        # Sensitivity to multiple testing. Permute group labels as a block for all genes.
        rng=random.Random(1643351)
        draws=10000
        count=Counter()
        family=Counter()
        for it in range(draws):
            rng.shuffle(r)
            val={g:abs(dot(r,x)) for g,x in candidate.items()}
            peak=max(val.values())
            for g in corr:
                count[g]+=val[g]>=abs(corr[g])-1e-10
                family[g]+=peak>=abs(corr[g])-1e-10
        for g in sorted(corr):
            correlations.append([accession,label,g,n,round(corr[g],4),round((1+count[g])/(1+draws),5),round((1+family[g])/(1+draws),5)])
save('stage','study gene pairs up down direction median_NPC median_neuron base_positive median_fold',sorted(summary))
save('association','study measure gene pairs spearman nominal_p family_p',correlations)
aa,bb=allhits.values()
background=Counter((aa[k],bb[k]) for k in aa.keys()&bb.keys() if k not in lookup)
save('background','GSE67528 GSE106589 count',[[a,b,n] for (a,b),n in sorted(background.items())])
print('Reference genes',sum(background.values()),background)

save('sensitivity','study measure marker primary_rho MXI1_marker_rho outcome_marker_rho adjusted_rho',sensitivity)
a,b=extra.values()
ids=(a.keys()&b.keys())-lookup.keys()
k=data['MXI1'][2]
eligible={i for i in ids if a[i][0]>=a[k][0] and b[i][0]>=b[k][0]}
positive={i for i in eligible if a[i][1]>0 and b[i][1]>0}
equal={i for i in eligible if a[i][1]>=a[k][1] and b[i][1]>=b[k][1]}
save('specificity','other_genes comparable_rises also_positive_ranks also_equal_or_stronger_ranks',
     [[len(ids),len(eligible),len(positive),len(equal)]])

"""Use the observations assembled by split.py. Third argument is the QC directory."""
from split import *
work=Path(sys.argv[3])
qc={}
for s in studies:
    with gzip.open(work/(s+'.recount_qc.gz'),'rt') as f:
        for r in csv.DictReader(f,delimiter='\t'):
            assert r['study']==s
            qc[r['external_id']]=r
with (cache/'screen.tsv').open() as f:
    joins={r['run']:r for r in csv.DictReader(f,delimiter='\t') if r['run'] in seen}
assert len(joins)==186
with (cache/'coverage_runs.csv').open() as f:
    for r in csv.DictReader(f):
        if r['study'] not in studies:
            continue
        q=qc[r['run']]
        assert abs(float(q['intron_sum_%'])-100*int(q['intron_sum'])/int(q['bc_auc.all_reads_all_bases']))<.011
        assert abs(int(q['bc_auc.all_reads_all_bases'])/int(r['total'])-1)<.0001
        j=joins[r['run']]
        groups[studies[r['study']],r['unit'],r['stage']].update({
            'all_i':int(q['intron_sum']),'all_j':int(q['junction_coverage']),
            'after':int(float(r['adjacent'])),'marker':int(j['marker']),'alt':int(j['alt']),'joins':int(j['all'])})
matched=[]
raw=[]
for study,start,end,n in [('GSE67528','NPC','Neuron',12),('GSE106589','NPC','Neuron',18),
                           ('GSE67528','iPSC','Neuron',12),('GSE67528','iPSC','NPC',12),
                           ('GSE61476','0','11',5),('GSE61476','11','31',12)]:
    left,right=subset(study,start),subset(study,end)
    units=sorted(left.keys() & right.keys())
    assert len(units)==n
    for k in ['i150','all_i','all_j','A','shared','after','marker','alt','joins']:
        for label,den,num2,den2 in [('per_total','total',None,None),('per_local','i150',None,None),
                                   ('per_global','all_j',None,None),('relative','all_j','i150','all_i'),
                                   ('per_introns','all_i',None,None)]:
            isjoin=k in ['marker','alt','joins']
            if label in ('per_global','relative') and not isjoin: continue
            if label=='per_introns' and k!='i150':continue
            if label=='per_local' and k in ['all_i','i150']:continue
            for jminimum in ([1,5] if isjoin else [0]):
                vals=[]
                for unit in units:
                    a,b=left[unit],right[unit]
                    if min(a['i150'],b['i150'])<500 or min(a[k],b[k])<jminimum:continue
                    if min(a[k],a[den],b[den])<=0:continue
                    v=Fraction(b[k]*a[den],a[k]*b[den])
                    if num2:v/=Fraction(b[num2]*a[den2],a[num2]*b[den2])
                    vals.append(v)
                matched.append([study,start,end,k,label,jminimum,n,len(vals),sum(x>1 for x in vals),sum(x==1 for x in vals),med(vals)])
for study,stage in sorted({(p,t) for p,u,t in groups}):
    vals=list(subset(study,stage).values())
    raw.append([study,stage,len(vals),*[sum(v[k] for v in vals) for k in ('total','all_i','all_j','marker','alt','joins','after')]])
write('library','study stage groups total all_intron_bases junction_coverage marker alt joins after',raw)
write('controls','study start end marker normalization min_joins paired eligible up tie median_fold',matched)

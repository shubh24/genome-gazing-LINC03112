"""Offline validation of E116. Run in this directory."""
import csv
import math
import subprocess
import sys


def rows(name):
    with open(name + '.csv') as f:
        return list(csv.DictReader(f))


def one(data, **terms):
    hit, = [r for r in data if all(r[k] == v for k, v in terms.items())]
    return hit


def validate_track(prefix, nt, expected):
    obs = rows(prefix+'observations')
    assert [(r['chrom'],int(r['relative_to_A']),float(r['signal'])) for r in obs] == expected
    assert all(r['strand']=='fwd' for r in obs)
    controls=rows(prefix+'calibration')
    assert len(controls)==2*nt and len(rows(prefix+'tracks'))==2*nt
    for r in controls:
        offsets=[]
        ks=[int(r['sites'+str(k)]) for k in range(3)]
        vs=[float(r['sum'+str(k)]) for k in range(3)]
        for j in range(3):
            assert math.isclose(ks[j]/sum(ks),float(r['ratio'+str(j)]),abs_tol=5.1e-7)
            assert math.isclose(vs[j]/sum(vs),float(r['weighted'+str(j)]),abs_tol=5.1e-7)
            if sum(ks)>=100 and 2*ks[j]>=sum(ks) and 2*vs[j]>=sum(vs):
                offsets.append(j)
        assert offsets==([0] if prefix else [])
        assert r['validated_offset']==('0' if prefix else '')
    d=rows(prefix+'dhrsx')
    win=rows(prefix+'windows')
    assert len(win)==25*nt
    for r in win:
        if r['locus']=='dhrsx':
            signals=[(int(x['coding_base_zero_based']),float(x['signal'])) for x in d if x['stage']==r['stage']]
        else:
            signals=[(int(x['relative_to_A']),float(x['signal'])) for x in obs
                     if x['stage']==r['stage'] and x['chrom']==r['locus']]
        chosen=[(j,v) for j,v in signals if int(r['first'])<=j<=int(r['last'])]
        assert len(chosen)==int(r['sites'])
        assert math.isclose(sum(v for j,v in chosen),float(r['sum']))
        for i in range(3):
            vals=[v for j,v in chosen if j%3==i]
            assert len(vals)==int(r['sites'+str(i)])
            assert math.isclose(sum(vals),float(r['sum'+str(i)]))
    shifts=rows(prefix+'shift')
    assert len(shifts)==6*nt and all(r['screen']=='0' and int(r['sites0'])<6 for r in shifts)
    return win


def controls():
    pairs=rows('end_pairs')
    assert len(pairs)==len(set((r['chrom'],r['stop_first_letter']) for r in pairs))==2016
    for r in pairs:
        for k in ('prior','end'):
            a,b=[float(r[k+'_minus'+j]) for j in ('3','2')]
            assert a+b<=float(r[k+'_sum'])
            assert int(r[k+'_both'])==int(min(a,b)>0)
            assert int(r[k+'_half'])==int(min(a,b)>0 and 2*(a+b)>=float(r[k+'_sum']))
    for summary in rows('end_groups')+rows('end_amount'):
        k=summary['region']
        keys=[k] if summary['filtering']=='individual' else ['end','prior']
        lo,hi={'all':(0,126),'positive':(1,126),'1-10':(1,10),'5':(5,5),'any':(0,126)}[summary['sites']]
        sub=[r for r in pairs if summary.get('partition','all') in ('all',r['partition'])
             and summary.get('stop_codon','all') in ('all',r['stop_codon'])
             and all(lo<=int(r[j+'_sites'])<=hi and float(summary.get('min_units',0))
                     <=float(r[j+'_sum'])<=float(summary.get('max_units','inf')) for j in keys)]
        assert len(sub)==int(summary['genes'])
        for k2 in ('both','half'):
            assert sum(int(r[k+'_'+k2]) for r in sub)==int(summary[k2])
    assert [sum(int(r[k]) for r in pairs) for k in ('end_both','prior_both','end_half','prior_half')]==[177,24,48,1]
    for sub in ('training','validation'):
        r=[x for x in rows('ends') if x['stage']=='5dpf' and x['subset']==sub]
        assert [int(x['relative_to_stop']) for x in sorted(r,key=lambda x:-float(x['sum']))[:2]]==[-3,-2]


def check():
    for r in rows('coordinates'):
        ref=one(rows('../animalstarts/sequences'),assembly='danRer11',chr=r['chrom'])
        for key in ('first','last'):
            assert r['danRer11_'+key]==ref[key]
        assert int(r['danRer7_last'])-int(r['danRer7_first'])==128
        assert r['aligned_bp']=='623' and r['differences']=='0'
    assert len(rows('sources'))==26 and all(len(r['sha256'])==64 for r in rows('sources'))
    assert one(rows('sources'),file='danRer11.ref.gz')['sha256']==one(rows('../animalstarts/refsha'),assembly='danRer11')['gz_sha256']
    words=rows('words')
    assert len(words)==256 and all(r['exact_both_strands']=='1' and r['one_difference_both_strands']=='0' for r in words)
    assert rows('genome')[0]['also_one_difference_unique']=='256'
    assert len(rows('models'))==6 and all(r['tested_models_covering_all_129bp']=='0' for r in rows('models'))
    partial,=rows('partial')
    assert partial['covered_bases']=='43' and partial['first_relative']=='86'
    assert one(rows('published'),transcript=partial['transcript'])['signal_48h']=='47'
    win=validate_track('',8,[('chr1',62,4),('chr1',66,2),('chr1',118,6),('chr1',123,11),('chr1',124,6),('chr9',23,6),('chr9',79,3)])
    alt=validate_track('second_',1,[('chr1',-184,1),('chr1',-79,1),('chr1',-74,4),('chr1',110,1)])
    for table,s,n in [(win,'5dpf',34),(win,'28hpf',38),(alt,'48h',20)]:
        assert int(one(table,stage=s,locus='dhrsx',region='dhrsx')['sites'])==n
    assert one(rows('second_rna'),strand='fwd',chrom='chr1',region='A')['sites']=='6'
    assert one(rows('second_rna'),strand='fwd',chrom='chr9',region='A')['sites']=='2'
    controls()
    subprocess.run([sys.executable,'g11_verify.py'],check=True)
    print('E116 checks passed. No stage passes the six-position rule for A.')


if __name__=='__main__':
    check()

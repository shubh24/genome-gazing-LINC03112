"""Offline checks for E121. No network or raw archive is necessary."""
from collections import Counter, defaultdict
import csv
import math
from fetch import SIZE, MD5, RUN
from followup import evaluate
from paired import summarize, FLAGS
from score import BASE


def read(name):
    with open(name+'.csv') as f:
        return list(csv.DictReader(f))


def one(rows, **criteria):
    hit, = [r for r in rows if all(r[k]==v for k,v in criteria.items())]
    return hit


def same(table,values):
    with open(table+'.csv') as f:
        actual=list(csv.reader(f))[1:]
    assert actual==[list(map(str,r)) for r in values]


def check_inputs():
    assert RUN=='SRR836199' and SIZE==3725212992 and MD5=='2788d1489b13d5bab321bac4ece79970'
    for name in ('scan','pair_scan'):
        row,=read(name)
        assert int(row['raw_reads'])==121349883 and int(row['short_or_ambiguous_prefix'])==55680
    assert read('scan')[0]['target']=='202'
    assert len(read('adapter'))==11
    assert read('adapter_modes')[0]['word']=='CGGGACCGGGGC'
    assert read('adapter_modes')[6]['word']=='CTGTAGGCACCA'
    assert read('adapter_modes')[6]['records']=='13954'
    steps=defaultdict(Counter)
    for r in read('steps'):
        steps[r['region'],r['partition']][r['step']]=int(r['reads'])
    for summary in steps.values():
        assert summary['candidates']==summary['adapter_failed']+summary['adapter_found']
        assert summary['adapter_found']==summary['sequence_failed']+summary['exact']
        assert summary['used']<=summary['exact']
    assert sum(s['candidates'] for (k,p),s in steps.items() if p=='target')==202


def check_targets():
    inputs=read('inserts')
    expected={(r['chrom'],int(r['relative_to_A'])):int(float(r['signal']))
              for r in read('../afishreading/observations')}
    for method in ['primary','strict']:
        actual=Counter()
        for r in inputs:
            if r['method']!=method or r['locus']=='dhrsx':continue
            start,n=int(r['first']),int(r['length'])
            assert start+n-1==int(r['last'])
            assert start+BASE[n]==int(r['p_ordinal'])
            assert start+BASE[n]+1==int(r['p_zero'])
            actual[r['locus'],int(r['p_ordinal'])]+=int(r['reads'])
        assert dict(actual)==expected and sum(actual.values())==38
    ends=[r for r in inputs if r['method']=='primary' and r['locus']=='chr1' and r['p_ordinal'] in {'123','124'}]
    assert [(r['first'],r['length'],r['reads']) for r in ends]==[('112','27','11'),('112','30','6')]
    assert all(r['distinct_inserts']==r['distinct_full_reads']=='1' for r in ends)
    d=one(read('overlap'),method='primary',locus='dhrsx',rule='ordinal')
    assert d['identical_site_counts']=='27' and float(d['overlap_units'])==146
    decisions=read('decisions')
    assert len(decisions)==6 and not any(r['accepted'] for r in decisions)
    same('screen',evaluate(inputs,decisions))
    assert all(r['pass']=='0' for r in read('screen'))


def check_controls():
    ctl=read('control_ends')
    for row in read('calibration'):
        s,v=int(row['sites']),int(row['reads'])
        a,b=int(row['phase_sites']),int(row['phase_reads'])
        assert s>=100 and a*2<s and b*2<v and row['passes']=='0'
        assert math.isclose(a/s,float(row['fraction_sites']),abs_tol=5.1e-7)
        assert math.isclose(b/v,float(row['fraction_reads']),abs_tol=5.1e-7)
    for p in ('train','test'):
        for n,mode in [('27','-12'),('30','-15')]:
            sub=[r for r in ctl if r['partition']==p and r['length']==n]
            assert len(sub)==31
            for key in ('sites','reads'):
                ranked=sorted(sub,key=lambda r:-int(r[key]))
                assert ranked[0]['first_before_stop']==mode
                if key=='sites' and p=='test':assert ranked[1]['first_before_stop']=='-14'
    pairs=read('paired')
    assert len(pairs)==1522
    mapping=defaultdict(list)
    for r in read('paired_mapping'):
        mapping[r['index']].append((int(r['exact']),int(r['one_change'])))
    end=defaultdict(Counter)
    for r in read('paired_endpoints'):
        i,n=int(r['first']),int(r['length'])
        assert int(r['p_site'])==i+BASE[n] and i+BASE[n] in {-3,-2}
        end[r['index'],r['side']][i,n]+=int(r['reads'])
    for r in pairs:
        k=r['index']
        assert len(mapping[k])==2
        assert int(r['unique_with_one_change'])==int(all(x==(1,0) for x in mapping[k]))
        for side in ('end','prior'):
            sub=end[k,side]
            both={j+BASE[n] for j,n in sub}=={-3,-2}
            single=both and len({j for j,n in sub})==1
            half=2*sum(sub.values())>=int(r[side+'_reads'])
            a,b=(-14,27) in sub,(-14,30) in sub
            exact=a and b and len(sub)==2
            test=[both,single,single and half,a,b,a and b,exact,exact and half]
            assert list(map(int,test))==[int(r[side+'_'+flag]) for flag in FLAGS[3:]]
    same('paired_totals',summarize())
    assert summarize()[0][3:]==[1522,124,26,9,9,82,4,0,0]
    assert summarize()[1][3:]==[1522,20,2,1,11,25,2,0,0]


if __name__=='__main__':
    check_inputs()
    check_targets()
    check_controls()
    print('E121 verified. The two day 5 peaks share one raw start. No length passed calibration.')

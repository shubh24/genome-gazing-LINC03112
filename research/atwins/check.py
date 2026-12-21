"""Offline verification of E115 results and agreement with E085 and E110."""
import csv
from statistics import median
from twins import ROOT, SOURCE, RES, SEQ, elements, mass, formula, aggregate, canonical, digest

def read(filename):
    with (ROOT/filename).open() as f:
        return list(csv.DictReader(f))

assert SOURCE==next(r['sha256'] for r in read('../amembrane/sources.csv') if r['input']=='ref.gz')
old = {r['variant']:r for r in read('../aformula/precursors.csv')}
actins=set(read('../afractions/actin.csv')[1]['accessions'].split())
assert len(actins)==6 and len(RES)==20
assert list(digest({'a':'MKGKPRP'},False))==[('a',1,'MK',0),('a',3,'GK',0),('a',5,'PR',0),('a',7,'P',0)]
assert ('a',1,'MKGKPR',2) in digest({'a':'MKGKPRP'},True)
assert ('a',1,'MKGKPRP',3) not in digest({'a':'MKGKPRP'},True)
for r in read('library.csv'):
    assert int(r['proteins'])==20414
    assert int(r['sites'])==sum(int(r[t]) for t in ['short','nonstandard','heavy','kept_sites'])
    assert int(r['distinct_sequences'])<=int(r['kept_sites'])
controls=read('controls.csv')
candidates=read('candidates.csv')
starts=read('starts.csv')
for mode,expected in [('plain',(507,650,6,18,166)),('study',(532,657,10,85,165))]:
    study=mode=='study'
    group=[r for r in starts if r['condition']==mode]
    assert len({x['sequence'] for x in group})==len(group)
    rows=[]
    for r in group:
        s=r['sequence']
        assert 9<=len(s)<=11 and s.startswith('M') and s[-1] in 'KR' and not set('KR')&set(s[:-1])
        assert formula(elements(s,study,1,1))==r['formula']
        if t:=r['exact_example']:
            assert formula(elements(t,study))==r['formula'] and canonical(t)!=canonical(s)
        assert bool(t)==bool(int(r['exact_sequences']))
        assert int(r['exact_sequences'])<=int(r['within5_sequences'])
        rows.append([s,s,len(s),int(r['excluded_proteins']),r['formula'],r['neutral_Da'],int(r['exact_sequences']),
                     None,None,None,int(r['within5_sequences'])])
    saved=[list(r.values())[1:] for r in read('counts.csv') if r['condition']==mode]
    assert [list(map(str,x)) for x in aggregate(rows)]==saved
    main=[r for r in group if r['length']=='10' and r['sequence'][1]!='M']
    assert len(main)==668 and sum(int(r['excluded_proteins']) for r in main)==683
    n=[int(r['exact_sequences']) for r in main]
    assert sum(x>0 for x in n)==expected[0]
    assert sum(int(r['within5_sequences'])>0 for r in main)==expected[1]
    assert sum(x>=expected[2] for x in n)==expected[4] and median(n)==(4 if study else 2)
    assert not any(r['formula']==old['actin']['formula'] for r in main)
    for r in controls:
        if r['condition']!=mode: continue
        q=r['target']
        assert old[q]['formula']==r['formula']
        matches=[x for x in candidates if x['condition']==mode and x['target']==q]
        assert len({(x['accession'],x['start'],x['sequence']) for x in matches})==len(matches)
        for x in matches:
            v=elements(x['sequence'],study)
            assert formula(v)==x['formula'] and int(x['exact'])==(r['formula']==x['formula'])
            assert abs(float(x['ppm']))<=5 and abs(float(x['ppm'])-1e6*(mass(v)/float(old[q]['neutral_Da'])-1))<2e-6
        keep=[x for x in matches if x['eligible']=='1']
        for label,items in [('within5',keep),('exact',[x for x in keep if x['exact']=='1'])]:
            assert len(items)==int(r[label+'_sites'])
            assert len({x['sequence'] for x in items})==int(r[label+'_sequences'])
            assert len({x['accession'] for x in items})==int(r[label+'_proteins'])
            assert len({canonical(x['sequence']) for x in items})==int(r[label+'_canonical'])
        if q=='A_AcOx':
            assert (int(r['exact_sequences']),int(r['within5_sequences']))==expected[2:4]
            assert {x['accession'] for x in keep if x['sequence']==SEQ['actin']}==actins
            assert [x['ppm'] for x in keep if x['sequence']==SEQ['other']]==['-2.904766']
print('E115 verified both models, all saved start counts and six control queries per model.')

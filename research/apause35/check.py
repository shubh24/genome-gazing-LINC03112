"""Verify E125 without a network request or a FASTQ file."""
from pathlib import Path
from tempfile import TemporaryDirectory
from extract import HERE, FULL, PREFIX, RUNS, read, CODE, offsets
from analyze import choose, derive

def rows(name):
    return read(HERE/name)

def nums(r,*keys):
    return tuple(int(r[k]) for k in keys)

# Compare with the sequence identified in E072 and codon-masked reads in E122.
codons=rows('reference.csv')
rat=next(r for r in rows('../animalstarts/sequences.csv') if r['assembly']=='rn7')
assert len(codons)==43 and rat['strand']=='+' and rat['chr']=='chr20'
assert ''.join(CODE[r['triplet']] for r in codons)==rat['prediction']
for i,(r,c) in enumerate(zip(codons,rows('../arattarget/codons.csv'),strict=True)):
    assert nums(r,'codon','start0','chr20_first_1based')==(i+1,3*i,int(rat['first'])+3*i)
    assert r['triplet']==c['rat_triplet'] and r['aa']==c['rat_aa']
assert [c['triplet'] for c in codons[33:36]]==['CGC','GAC','GCG']

# Independent checks against archived E008 and E122 hits.
events=rows('events.csv')
assert len(events)==len({(r['run'],r['record']) for r in events})
for run in RUNS:
    data=[r for r in events if r['run']==run]
    for r in data:
        assert (r['part']=='prefix')==(run!=FULL or int(r['record'])<=PREFIX)
        if r['exact']:
            assert r['one_mm']==r['exact']==r['legacy']
    earlier=rows('../../fullrat/matches.csv' if run==FULL else '../../rawcheck/matches.csv')
    assert {r['record']:int(r['legacy']) for r in data if r['legacy']}=={
        r['record']:int(r['reference_start_zero_based'])-int(r['read_start_zero_based'])
        for r in earlier if r['run']==run}
    if run==FULL:
        assert [sum(bool(r[k]) for r in data) for k in ['exact','legacy','one_mm']]==[103,124,110]
        for key in ['legacy','one_mm']:
            for method in ['E008','refit']:
                expected={r['record']:int(r['p_zero_based']) for r in rows('../arattarget/assignment.csv')
                          if r['method']==key and r['offsets']==method}
                assert expected=={r['record']:p for r,p in choose(data,key,offsets(run,method))}
controls=rows('control.csv')
for r in controls:
    t,n,a,b,x=nums(r,'tag','n_start','top','second','offset')
    assert n>=150 and a>=1.4*b and 11<=x<=20 and offsets(r['run'],r['rule'])[t]==x
    if r['run']==FULL and r['mode']!='insert':
        z=next(z for z in rows('../arattarget/controls.csv') if z['subset']=='full'
               and z['offsets']==r['rule'] and z['tag']==r['tag']
               and z['counts']=={'raw':'raw','read':'distinct'}[r['mode']])
        assert nums(r,'f0','f1','f2')==nums(z,'frame_A','frame1','frame2')
# Rebuild all local tables in a temporary directory.
with TemporaryDirectory() as tmp:
    derive(Path(tmp))
    for name in ['counts.csv','lengths.csv','profile.csv','shifts.csv']:
        assert (Path(tmp)/name).read_bytes()==(HERE/name).read_bytes()
counts={(r['run'],r['part'],r['rule'],r['selection'],r['mode']):r for r in rows('counts.csv')}
assert len(counts)==135
for r in rows('../pause/peaks.csv'):
    if r['site']!='P':
        continue
    z=counts[r['run'],'prefix','E008','legacy','raw' if r['filter']=='all' else 'read']
    assert nums(z,'assigned','window','bin35','n_top_bin')==nums(r,'count','window27_41','codon35','maximum')
    assert z['top_bins']==r['highest_codons']
for rule,expected in [('refit',(44,34,1,0,5,2)),('E008',(73,56,2,5,6,2))]:
    r=counts[FULL,'full',rule,'exact','raw']
    assert nums(r,'assigned','window','p102','p103','p104','p105')==expected
    assert all(counts[FULL,'remaining',rule,key,'raw']['p102']=='0' for key in ['exact','legacy','one_mm'])
    assert all(counts[FULL,'full',rule,key,'raw']['p99']=='0' for key in ['exact','legacy','one_mm'])
assert [counts[FULL,'full','refit','exact',m]['p104'] for m in ['raw','read','umi_proxy','insert','start']]==list('54411')
glock=[r for r in rows('coverage.csv') if r['study']=='SRP264878']
assert len(glock)==6 and sum(int(r['total_examined']) for r in glock)==3648848
assert sum(int(r['reads']) for r in glock)==530337223
# Exploratory arithmetic. Assume unweighted fractions and rounding to a whole percent.
before=[n for n in range(218) if round(100*n/217)==87]
after=[n for n in range(132) if round(100*n/131)==79]
assert before==[188,189] and after==[103,104]
assert {a-b for a in before for b in after}=={84,85,86}
print('E125 passed. A peak at the exact P35 position did not repeat in the available data.')

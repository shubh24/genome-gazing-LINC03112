"""Offline verification of E127."""
import csv
from pathlib import Path
HERE=Path(__file__).resolve().parent
def rows(name):
    with (HERE/name).open() as f:
        return list(csv.DictReader(f,delimiter='\t' if name.endswith('.tsv') else ','))
m=rows('runs.tsv')
runs={r['run_accession'] for r in m}
assert runs=={'SRR21503369','SRR21503376','SRR21503384'}
assert (HERE/'../mouse/window.txt').read_text().strip()[3102:3111]=='GACGTGGAC'
assert all(int(x['placements_in_mm39'])==0 for x in rows('reference.csv'))
cover={r['run']:r for r in rows('coverage.csv')}
assert runs==set(cover)
for r in m:
    c=cover[r['run_accession']]
    assert (c['reads'],c['letters'],c['genes'])==(r['read_count'],r['base_count'],'3777')
groups={(u,t):set() for u in runs for t in ['0','5']}
for c in rows('calibration.csv'):
    n,a,b,k,q=[int(c[x]) for x in ['train','peak','next','test','frame_A']]
    assert k==q+int(c['frame1'])+int(c['frame2'])
    ok=n>=100 and a>0 and 10*a>=14*b and k>=100 and 2*q>=k
    assert ok==bool(int(c['pass']))
    if ok:groups[c['run'],c['trim']].add(int(c['read_length']))
ms=rows('matches.csv')
bd={(r['run'],r['condition']):r for r in rows('bounds.csv')}
for v in rows('summary.csv'):
    run,trim=v['run'],v['trim']
    x=[r for r in ms if r['run']==run and r['trim']==trim]
    assert sum(int(r['count']) for r in x)==int(cover[run]['target_seed_reads'])
    assert len(x)==int(cover[run]['unique_raw_sequences'])
    exact=[r for r in x if int(r['valid'])]
    assert len(exact)==int(v['different_reads'])
    assert sum(int(r['count']) for r in exact)==int(v['exact_reads'])
    y={(int(r['left']),int(r['insert_length'])) for r in exact}
    assert len(y)==int(v['inserts'])
    assert len(groups[run,trim])==int(v['accepted_lengths'])
    assert groups[run,trim]==set(map(int,v['read_lengths'].split()))
    if trim=='5':
        assert len(y)==int(bd[run,'all']['inserts'])
        assert sum(82<=p<=94 for p,l in y)==int(bd[run,'possible_P35']['inserts'])
        assert sum(58<=p<=112 for p,l in y)==int(bd[run,'possible_P27_41']['inserts'])
        assert sum(p<=105 and p+l>=108 for p,l in y)==int(bd[run,'includes_36']['inserts'])
positions=rows('positions.csv')
for z in rows('sensitivity.csv'):
    if z['offset_shift']!='0':continue
    p=[r for r in positions if all(r[k]==z[k] for k in ('run','trim','rule'))]
    assert len(p)==42
    for k in ('full_types','raw','inserts'):
        assert int(z[k])==sum(int(r[k]) for r in p)
    assert p[34]['P_codon']=='35' and p[34]['next_A_codon']=='36'
    assert p[34]['inserts']==z['inserts_P35'] and p[33]['inserts']==z['inserts_A35']
print('E127 run sizes, mouse sequence, position controls and coverage agree')

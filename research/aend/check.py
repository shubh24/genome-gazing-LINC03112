"""Check all saved summaries offline. Run with python3 check.py."""
from ends import annotate, neurons, summary, table

def same(name,rows):
    assert [list(item.values()) for item in table(name)]==[list(map(str,x)) for x in rows], name

rows,windows=neurons()
same('neurons',rows)
same('windows',windows)
controls=table('../initiation/frames')
for r in table('neurons'):
    if r['method'] in ('main','expanded'):
        prev=next(x for x in controls if x['run']==r['run'] and x['range']==r['method'] and x['collapsed']=='0')
        assert r['interior']==prev['total'] and r['A_interior']==prev['A']
    assert int(r['late'])==sum(int(r[k+'_late']) for k in ('A','phase2','phase1'))
    assert int(r['end'])==sum(int(r[k+'_end']) for k in ('A','phase2','phase1'))
    assert r['end']=='0'
    if r['arm']=='solvent':
        assert r['A_late']==r['minus3_A_end']==r['plus3_A_end']=='0'
same('stages',annotate(table('anchors')))
same('development',summary(table('stages')))
hits=[r for r in table('stages') if r['pass60']==r['full']==r['all_end_A']=='1']
assert len(hits)==1 and hits[0]['run']=='SRR5680918'
assert hits[0]['inferred_sites']=='117 120 123'
assert hits[0]['left']=='107' and hits[0]['copies']=='1'
assert hits[0]['dominant']=='112' and hits[0]['total']=='163'
audit=table('copies')
assert len(audit)==1 and audit[0]['single_tag_difference']=='4' and audit[0]['length']=='28'
assert len(table('inputs'))==6 and len(table('development'))==12
assert len(table('controls_sha'))==3
for row in table('inputs')+table('controls_sha'):
    assert len(row['sha256'])==64
for c in table('phase'):
    n=[int(c['p'+str(i)]) for i in range(3)]
    assert sum(n)<100 or max(n)*2<sum(n)
    if c['group']=='other_autosomes' and c['anchor']=='28':
        assert n==[449,317,539] and int(c['genes'])==15144
    subset=[r for r in table('known') if r['group']==c['group'] and r['anchor']==c['anchor']]
    assert [int(r['relative_left']) for r in subset]==list(range(-30,30))
assert len(table('phase'))==3
for method,expect in [('main',[72,70]),('expanded',[216,214])]:
    rep=[r for r in table('recovery') if r['method']==method]
    assert len(rep)==7 and all(r['tested']==r['anchor'] and r['reverse']=='0' for r in rep)
    assert [sum(int(r[k]) for r in rep if int(r['codon'])>=40) for k in ['tested','retained']]==expect
by_site=table('influence')
assert len(by_site)==90
assert [sum(int(r['different_reads']) for r in by_site if int(r['phase'])==i) for i in range(3)]==[27,24,112]
assert [sum(int(r['phase'])==i for r in by_site) for i in range(3)]==[27,24,39]
top=max(by_site,key=lambda r:int(r['different_reads']))
assert (top['gene'],top['different_reads'],top['full_markers'])==('CAPNS1','74','0')
print('End-of-A counts verified in two human studies. No replicated signal.')

"""Offline consistency tests. Run from this folder."""
import csv,hashlib,statistics
from pathlib import Path
def rows(name):
    with open(name+'.csv') as f:return list(csv.DictReader(f))
def keyed(name,key='run'):
    items=rows(name)
    result={r[key]:r for r in items}
    assert len(result)==len(items)
    return result
g=keyed('genes')
s=keyed('signals')
assert len(g)==57 and len(s)==32
h=keyed('hek_sources')
assert len(h)==22 and sum(float(s[k]['target'])>0 for k in h)==4
for k,r in s.items():
    assert all(r[j]==g[k][j] for j in ['series','sample','title'])
    assert abs(float(r['target'])-float(r['target_chrX'])-float(r['target_chrY']))<1e-6
summary=keyed('hek_summary','group')
for group,r in summary.items():
    pair=[x for k,x in s.items() if k in h and x['sample'] in (r['first_sample'],r['second_sample'])]
    assert len(pair)==2
    for j in ('target','first','shared','RNF2_TPM','LINC03112_TPM'):
        assert abs(float(r[j])-statistics.mean(float(x[j]) for x in pair))<1e-6
for k,expected in [('target',3.48),('shared',3.77),('LINC03112_TPM',3.71)]:
    assert round(float(summary['double_no_siRNA'][k])/float(summary['untreated_WT'][k]),2)==expected
t=rows('time')
assert len(t)==14
for k,ratio in [('SOX17',3.06),('GATA4',2.41),('target',3.39)]:
    assert round(float(t[1][k])/float(t[0][k]),2)==ratio
assert len(rows('nascent'))==6
assert len(rows('h9_binding'))==8
for r in rows('h9_binding'):
    assert float(r['locus'])==float(r['boundary_left'])==0<float(r['boundary_right'])
assert len(rows('npc'))==15
assert len([r for r in rows('npc') if not r['LINC03112']])==2
assert len(rows('h9_deletions'))==6*61
assert len(rows('h9_summary'))==20*4
a,b,c,d,e=map(keyed,['h9_author','h9_counts','h9_manifest','h9_rates','h9_local'])
assert len(a)==6 and set(a)==set(b)==set(c)==set(d)==set(e)
assert sum(int(r['pairs']) for r in b.values())==210470490
assert sum(int(r['bytes']) for r in c.values())==20818795563
for k,r in b.items():
    assert a[k]['sample']==r['sample'] and a[k]['suffix']==d[k]['suffix']
    assert float(d[k]['A30'])==round(1e8*int(r['A30'])/int(r['pairs']),5)
    assert int(r['A30'])>=int(r['distinct_A30'])
    assert len(r['sha256'])==64 and len(c[k]['md5'])==32
    assert (int(e[k]['one_less_C'])>int(e[k]['reference']))==(d[k]['state']=='loss')
print('RNA controls, marker panel, neural precursor libraries and coverage checks passed')

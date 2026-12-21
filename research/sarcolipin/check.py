"""Reconcile the independent measurements and repeat the decision without raw files."""
import csv
from pathlib import Path
from fractions import Fraction

def rows(name):
    with Path(name+'.csv').open() as f:
        return list(csv.DictReader(f))

def key(v):
    return v['run'],v['stage'],float(v['ps'] or 0)
frames={key(v):int(v['recovered_pairs']) for v in rows('pair_frames')}
assert len(frames)==8*144 and frames=={key(v):int(v['matched']) for v in rows('quality_frames')}
p=rows('proximity')
assert len(p)==808
for r in p:
    assert 0<=int(r['site_positions_near_18'])<=18
    assert int(r['shared_pairs_20'])<=int(r['correct_pairs_28'])==frames[r['run'],'md',int(r['ps'])]
structures=rows('structures')
native={(r['pump'],r['peptide']) for r in structures if int(r['in_4h1w'])}
second={(r['pump'],r['peptide']) for r in structures if int(r['in_3w5a'])}
assert (len(native),len(second),len(native & second))==(28,24,20)
assert native=={(r['pump'],r['peptide']) for r in rows('native_pairs')}
assert len(rows('placements'))==8
for r in rows('placements'):
    assert abs(float(r['error_degrees']))<.2
    assert int(r['initial_pairs'])==0
    assert float(r['centre_difference_from_sln0_nm'])<.001
rates={}
for r in rows('pair_summary'):
    run=r['run']
    correct=sum(frames[run,'md',ps] for ps in range(500,1001,10))
    assert correct==int(r['recovered'])
    assert int(r['opportunities'])==28*51
    assert correct==sum(int(v['frames_hit']) for v in rows('pair_occupancy') if v['run']==run)
    rates[run]=Fraction(correct,28*51)
    assert abs(float(r['fraction'])-rates[run])<1e-8
for v in rows('quality_runs'):
    assert abs(float(v['last_recall'])-rates[v['run']])<=1e-6
passed=[]
for r in rows('pair_gate'):
    a=r['angle']
    u,v=rates['sln'+a],rates['scr'+a]
    assert all(abs(float(r[k])-w)<1e-8 for k,w in zip(('sarcolipin','shuffle','difference'),(u,v,u-v)))
    ok=u>=Fraction(1,2) and u-v>=Fraction(1,10)
    assert int(r['pass'])==ok
    if ok:
        passed.append(a)
assert len(rates)==8 and {r['angle'] for r in rows('pair_gate')}=={'0','90','180','270'}
print('Angles passing both criteria:',passed)
assert passed==[]
assert [int(v['recovered']) for v in rows('pair_summary')]==[15,117,0,0,91,41,109,14]
ret=rows('retention')
assert len(ret)==144 and ret[0]['recovered_pairs']=='16' and ret[42]['recovered_pairs']=='23'
assert sum(int(r['recovered_pairs']) for r in ret[-51:])==931
assert len(rows('run_checks'))==8 and len(rows('retention_checks'))==1
print('Sarcolipin contact and retention checks passed')

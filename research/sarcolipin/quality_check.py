"""Validate saved simulation checks without the original molecular trajectories."""
import csv
from collections import Counter
from statistics import mean
from pathlib import Path

root=Path(__file__).resolve().parent
def records(name):
    with (root/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))

angles=(0,90,180,270)
runs=[t+str(a) for t in ('sln','scr') for a in angles]
r=records('quality_runs')
p=records('placements')
f=records('quality_frames')
assert [x['run'] for x in r]==[x['run'] for x in p]==runs
assert len(f)==1152
for i,run in enumerate(runs):
    placement=p[i]
    assert Counter(placement['sequence'])==Counter(p[0]['sequence'])
    assert abs(float(placement['error_degrees']))<.2
    assert float(placement['centre_difference_from_sln0_nm'])<.001
    assert int(placement['initial_pairs'])==0
    assert int(placement['recentered_pairs'])==[17,5,0,7][i%4]
    frames=[x for x in f if x['run']==run]
    assert [v['stage'] for v in frames]==['box','min']+['eq']*41+['md']*101
    assert [float(v['ps']) for v in frames[2:43]]==[t*2.5 for t in range(41)]
    assert [float(v['ps']) for v in frames[43:]]==[t*10 for t in range(101)]
    assert all(abs(int(x['matched'])/28-float(x['recall']))<1e-6 for x in frames)
    assert all(0<=int(x['matched'])<=28 for x in frames)
    assert abs(mean(int(x['matched'])/28 for x in frames[-51:])-float(r[i]['last_recall']))<1e-6
    assert abs(mean(float(x['centre_offset_nm']) for x in frames[-51:])-float(r[i]['last_offset_nm']))<2e-6
    assert abs(mean(float(x['tilt_deg']) for x in frames[-51:])-float(r[i]['last_tilt_deg']))<2e-6
    assert abs(mean(float(x['drift_nm']) for x in frames[-51:])-float(r[i]['last_drift_nm']))<2e-6
    assert 300<=float(r[i]['mean_K'])<=320
print('Independent sarcolipin checks passed')

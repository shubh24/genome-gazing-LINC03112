"""Verify E120 saved tables without a download."""
import csv
from collections import Counter
from pathlib import Path

from compare import HERE, SHA, ISO, forms, query

def read(name):
    with (HERE/(name+'.csv')).open() as stream:
        return list(csv.DictReader(stream))

a=query()
assert len(a)==42 and a.count('C')==2 and a.count('M')==1
assert read('sources')[0]['sha256']==SHA
d={r['group']: r for r in read('chains')}
assert [int(d[k]['unique']) for k in ('A','library','matched_unique_chains')]==[1,5891,153]
assert [int(d[k]['full_IL']) for k in d]==[1,0,0]
assert [int(d[k]['any8_IL']) for k in d]==[1,0,0]
assert d['matched_unique_chains']['min_length']=='43'
assert d['matched_unique_chains']['at_least_A_KD']=='0'
assert sum(int(r['checked']) for r in read('calculation'))==162
assert sum(int(r['rows']) for r in read('calculation'))==165
assert len(read('discrepancies'))==3 and all(r['identifier'].startswith('Q9R063-1') for r in read('discrepancies'))
ranges={r['group']:r for r in read('mass_ranges')}
assert [int(ranges[k]['count']) for k in ('features','theory','tissue')]==[566,165,23]
assert int(ranges['features']['below4000'])+int(ranges['features']['from4000_to_below5000'])==32
pred={tuple(z[:4]):z[4:] for z in forms(a)}
assert len(pred)==12 and abs(pred[0,0,0,0][0]-4744.59666474)<1e-7
records=read('mass')
assert len(records)==36
for r in records:
    key=tuple(int(r[k]) for k in ('remove_M','acetyl','oxidized','disulfide'))
    target,z1,z2=pred[key]
    assert abs(target-float(r['prediction_Da']))<1e-6
    assert z1==int(r['low_charge'])==4 and z2==int(r['high_charge'])==9
    for masskey,error,steps in [('closest_Da','abs_ppm',0),('closest_shifted_Da','shifted_abs_ppm',int(r['isotope_steps']))]:
        assert abs(steps)<=2
        gap=abs((float(r[masskey])-target-steps*ISO)*1e6/target)
        assert abs(gap-float(r[error]))<1e-4 and gap>10
assert min(float(r['abs_ppm']) for r in records if r['comparison']=='features' and r['remove_M']=='0')==30.75862
assert [(int(r['within_3ppm']),int(r['within_10ppm'])) for r in read('controls')]==[(12,14),(20,23),(24,28),(5,7),(9,13),(11,15)]
counts=Counter()
for r in read('inventory'):
    counts[r['source']]+=int(r['files'])
assert counts=={'MSV000096472':33,'MSV000092360':45}
print('E120 checked the rn7 query, eight intact and four processed forms, three mass comparisons, controls and inventory.')

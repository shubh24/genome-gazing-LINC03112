"""Verify aggregate results without any network or subject-level data."""
import csv
from collections import Counter,defaultdict
def read(name):
    with open(name+'.csv') as f:return list(csv.DictReader(f))
def add(rows,col):return sum(int(x[col]) for x in rows)
files=read('files')
assert len(files)==6 and add(files,'reads')==1147686144
arms={r['run']:r['arm'] for r in files}
assert Counter(arms.values())=={'solvent':3,'treated':3}
assert len(read('calibration'))==108
assert len(read('calls'))==9 and len(read('windows'))==54
assert len(read('profiles'))==12 and len(read('frames'))==24
assert all(len(r['md5'])==32 and len(r['hits_sha256'])==64 for r in files)
for k in arms:
    gram=[r for r in read('profiles') if r['run']==k and r['range']=='main']
    assert len(gram)==1
    assert (float(gram[0]['start_percent'])>15)==(arms[k]=='treated')
    pos=[r for r in read('positions') if r['run']==k]
    aq=[r for r in read('quality') if r['run']==k and r['subset']=='T' and r['reason']=='exact']
    assert add(pos,'reads')==add(aq,'reads')
    for name,zero in [('A',0),('B',-106),('upstream',-339)]:
        for label,lo,hi in [('main',27,30),('expanded',24,35)]:
            entries=[r for r in pos if lo<=int(r['length'])<=hi and abs(int(r['estimated_site'])-zero)<=2]
            w=next(r for r in read('windows') if r['run']==k and r['range']==label and r['start']==name)
            assert int(w['near'])==add(entries,'reads') and int(w['boundaries'])==len(entries)
            assert int(w['left_count'])==len({r['left'] for r in entries})
for label in ['main','expanded','anchor']:
    assert [r['start'] for r in read('calls') if r['range']==label and r['meets_thresholds']=='1']==['B']
for site,sol,treated in [('A',[0,0,0],[0,1,0]),('B',[0,0,2],[0,5,8]),('upstream',[0]*3,[0]*3)]:
    assert [int(r['near']) for r in read('windows') if r['range']=='main' and r['start']==site]==sol+treated
for label,exp in [('main',[2,2,1]),('expanded',[15,4,3])]:
    rows=[r for r in read('frames') if arms[r['run']]=='solvent' and r['range']==label and r['collapsed']=='0']
    assert [add(rows,k) for k in ('A','B','other')]==exp
    assert all(int(r['total'])==sum(int(r[q]) for q in ('A','B','other')) for r in rows)
assert [int(r['boundaries_by_run']) for r in read('sensitivity') if r['range']=='main' and r['site']=='B']==[2,7]
assert [int(r['kept_in_range']) for r in read('recovery') if r['range']=='main' and r['strand']=='+']==[23,24,24]
assert add(read('recovery'),'tested')==432
assert all(int(r['exact_anchor'])==0 for r in read('recovery') if r['strand']=='-')
print('Start and frame checks passed')
rna=read('rna')
assert len(rna)==6 and add(rna,'reads')==126873571
assert add(rna,'bytes')+add(files,'bytes')==22495496861
for g,expected in [('treated',[38,11,3]),('solvent',[38,18,0])]:
    group=[r for r in rna if r['arm']==g]
    assert len(group)==3
    assert [add(group,k+'_forward')+add(group,k+'_reverse') for k in ('first','A','B_center')]==expected
    for r in group:
        for k in ['first','A','B_center','before','after']:
            assert round((int(r[k+'_forward'])+int(r[k+'_reverse']))*1e6/int(r['reads']),5)==float(r[k+'_rpm'])
print('Matched RNA checks passed')

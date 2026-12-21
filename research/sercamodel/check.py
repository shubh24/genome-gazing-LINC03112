"""Verify the saved simulation tables without a simulation package."""
import csv
from collections import Counter
from statistics import mean
from pathlib import Path

def rows(name):
    with Path(name+'.csv').open() as file:
        return list(csv.DictReader(file))

summary={r['run']:r for r in rows('summary')}
frames=rows('contacts')
stages=rows('stages')
assert len(summary)==8 and len(frames)==808 and len(stages)==344
for run,s in summary.items():
    a=[r for r in frames if r['run']==run]
    b=[r for r in stages if r['run']==run]
    assert [float(r['ps']) for r in a]==list(range(0,1001,10))
    assert [r['stage'] for r in b]==['box','min']+['eq']*41
    assert [float(r['ps']) for r in b[2:]]==[2.5*i for i in range(41)]
    assert int(b[0]['site_n_06'])==int(b[1]['site_n_06'])==0
    assert b[-1]['site_n_06']==a[0]['site_n_06']
    for key in ['site_n_05','site_n_06','site_n_07','site_n_08','any_n_06']:
        assert abs(mean(int(r[key]) for r in a)-float(s['mean_'+key]))<1e-8
    assert all(len(set(r['site_ids_06'].split()))==int(r['site_n_06']) for r in a)
    assert abs(mean(int(r['site_n_06']) for r in a[50:])-float(s['last_half_site_n_06']))<1e-8
for angle in ['0','180']:
    for real,control in [('pt','scr'),('li','lscr')]:
        assert Counter(summary[real+angle]['helix'])==Counter(summary[control+angle]['helix'])
    for k in ('05','06','07','08'):
        key='mean_site_n_'+k
        assert (float(summary['li'+angle][key])>float(summary['lscr'+angle][key]))==(angle=='180')
def starts(run):
    return int(next(x for x in frames if x['run']==run)['site_n_06'])
assert list(map(starts,['li0','lscr0','li180','lscr180']))==[1,2,9,0]
assert [int(r['at_least_as_high_in_1000']) for r in rows('shuffles') if r['segment']=='LINC']==[590,171,522]
assert len(rows('ranks'))==54
print('SERCA2 models verified')

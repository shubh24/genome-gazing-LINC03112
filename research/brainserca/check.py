"""Run in this folder without raw files to verify the saved comparison tables."""
import csv,collections,sys
from pathlib import Path
assert __debug__
def rows(name):
 return list(csv.DictReader(open(name+'.csv')))
def counts(x,k):return sum(int(r[k]) for r in x)
def keyed(name,key):
 data=rows(name)
 assert len({r[key] for r in data})==len(data)
 return {r[key]:r for r in data}
assert counts(rows('reports'),'rows')==88746
assert counts(rows('workbook'),'reported_SERCA2_count')==15
assert counts(rows('size'),'accessions')==1354
assert rows('size')[0]['accessions']=='0'
assert set(x['accession'] for x in rows('published'))=={'P16615'}
public=rows('published')
assert len(public)==29
samples=keyed('samples','run'); files=keyed('files','file')
mgf=[v for k,v in files.items() if k.endswith('.mgf')]
assert len(mgf)==len(samples)==60 and counts(mgf,'bytes')==9120876453
assert {v['file'][:-4] for v in mgf}==set(samples)
if '--preliminary' in sys.argv:raise SystemExit()
runs=keyed('runs','run');maps=keyed('mapping','run')
assert set(runs)==set(samples)==set(maps)
assert {(v['bait'],v['replicate'],v['fraction']) for v in samples.values()}=={(b,str(i),str(j)) for b in ['APP','FE65'] for i in range(1,4) for j in range(1,11)}
for k,v in samples.items():
 assert all(v[j]==runs[k][j]==maps[k][j] for j in v)
 assert int(runs[k]['spectra'])>0 and runs[k]['spectra']==maps[k]['spectra']
 assert int(maps[k]['overlap'])>int(maps[k]['next_overlap'])
 assert maps[k]['fraction']==maps[k]['batch']
assert len({v['dat'] for v in maps.values()})==60
data=rows('candidates')
for s in rows('summary'):
 c=[r for r in data if r['group']==s['group'] and r['peptide']==s['peptide']]
 assert len(c)==int(s['mass'])
 assert sum(r['passes']=='True' for r in c)==int(s['screen'])
 assert sum(r['passes']=='True' and float(r['tail'])<=.01 for r in c)==int(s['shuffle'])
 assert sum(r['alternate_passes']=='True' and float(r['alternate_tail'])<=.01 for r in c)==int(s['alternate_pass'])
assert counts(rows('summary'),'mass')==len(data)
cal=rows('calibration')
assert len(cal)==len(public)
assert collections.Counter((x['dat'],x['seq'],x['mz']) for x in public)==collections.Counter((x['dat'],x['peptide'],x['reported_mz']) for x in cal)
for x in rows('competition'):
 assert (float(x['score'])>float(x['best_score']))==(x['above_all']=='True')
 assert any(v['scan']==x['scan'] and v['run']==x['run'] and v['peptide']==x['peptide'] for v in data)
print(len(runs),'files;',counts(runs.values(),'spectra'),'spectra;',counts(runs.values(),'excluded'),'excluded.')
extra=rows('tunar_extra')
assert {r['peptide'] for r in extra}=={'MVITSENDEDRGGQEK'}
assert all(r['run'] in runs for r in extra)
print('Extra TUNAR passes',sum(r['passes']=='True' and float(r['tail'])<=.01 for r in extra))
assert counts(runs.values(),'spectra')==945117 and counts(runs.values(),'excluded')==7
targets=[r for r in data if r['group']=='LINC03112']
assert len(targets)==1604 and all(r['passes']=='False' and r['alternate_passes']!='True' for r in targets)
assert len(extra)==1869 and all(r['passes']=='False' and r['alternate_passes']!='True' for r in extra)
v=rows('shuffle_maxima')
assert len(v)==500 and len(rows('ions'))==6
for col,n in [('maximum',16),('screen_max',10)]:
 assert sum(float(r[col])>=float(v[0][col]) for r in v)==n
assert sum(x['group']=='SERCA2' and x['pass_all']=='True' and x['tol']=='0.2' for x in rows('control_tolerance'))==9
assert next(x for x in rows('tolerance') if x['tolerance']=='0.2')['passes']=='False'
print('All study checks passed.')

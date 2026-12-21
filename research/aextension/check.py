"""Offline consistency and arithmetic checks. Run in research/aextension."""
from rna import table,translated,rc,sub
from footprints import calculate
from ends import annotate
from collections import Counter
from statistics import median
from pathlib import Path
from hashlib import sha256
def same(actual,expected):
    assert [[str(x) for x in row] for row in actual]==[list(r.values())for r in table(expected)]
s=rc(sub(2583844,2584154))
assert len(s)==311 and s[126:133]=='TGAGCGC' and translated(s).count('*')==1
assert s.index('ATG',129)==182
models=table('models')
assert len(models)==3 and len({r['after_Astart_sha256']for r in models})==2
for r in models:
    assert r['name'] in {x['model']for x in table('../synthesis/starts')}
    assert int(r['next_stop'])==399 and r['triplet']=='TAA'
    assert int(r['potential_length'])==399//3==133 and int(r['additional'])==133-42
    assert int(r['transcript_length'])==int(r['A_offset'])+311+int(r['last_hi'])-int(r['last_lo'])+1
    starts=[(int(z['offset']),int(z['phase']),int(z['next_stop']))for z in table('starts') if z['model']==r['name']]
    assert starts==[(182,2,281),(324,0,399),(357,0,399)]
scores=table('scores')
for r in scores:assert int(r['passed'])==int(float(r['bits'])>=float(r['threshold']))
screen=table('secis')
assert len(screen)==28
for r in screen:
    h=[s for s in scores if s['target']==r['gene']]
    assert r['max_bits']==str(max((float(s['bits'])for s in h),default=''))
    assert int(r['passing_hits'])==sum(int(s['passed'])for s in h)
assert [r['gene'] for r in screen if not r['accession']]==['TXNRD3']
assert sum(int(r['passing_hits'])>0 for r in screen[3:])==12
assert all(r['passing_hits']=='0' and float(r['max_bits'])==7.3 for r in screen[:3])
sites,frames=calculate()
same(sites,'sites');same(frames,'frames')
same([row[:12]for row in annotate(table('limited'))],'limited_frames')
assert sum(int(r['copies'])for r in table('limited_frames'))==6
assert not any(int(r['pass50']) for r in table('limited_frames'))
for method,counts in [('main',(1,0,0)),('wide',(1,3,2)),('first24',(4,5,6))]:
    sample=[r for r in table('frames') if r['arm']=='solvent' and r['shift']=='0' and r['method']==method]
    assert len(sample)==3 and tuple(sum(int(r[k])for r in sample)for k in ('early_A','early_1','early_2'))==counts
for source in table('alignments'):
    track=source['track'];p=track[:-3]
    assert sum(int(r['n']) for r in table('exclusions')if r['panel']==p)==int(source['assemblies'])
    assert sum(r['panel']==p for r in table('comparison'))==int(next(r['n']for r in table('exclusions')if r['panel']==p and r['criterion']=='retained'))
selected={(r['panel'],r['assembly'])for r in table('../kozak_mammals/species')}
animals=[r for r in table('comparison')if r['assembly']!='hg38' and (r['panel'],r['assembly']) in selected]
assert len(animals)==len({r['species']for r in animals})==170
assert sum(int(r['open'])for r in animals)==159
assert sum(int(r['open']) and r['shift']=='0' for r in animals)==92
for v,values in [(animals,(170,42,37)),([r for r in animals if r['bases']=='182'],(91,42,39))]:
    assert (len(v),*[median(int(r[k])for r in v)for k in ('A_matches_42','extra_matches_42')])==values
print('E104 passed. Three RNA models. SECIS controls 12/24. Six neuron runs. Six narrow developmental screens. Primate species 170.')

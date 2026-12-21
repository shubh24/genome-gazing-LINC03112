"""Offline checks for the candidate screen and the separate K562 comparison."""
from collections import Counter
from math import sqrt
import re
from inputs import rows,candidates

def table(name):
    return rows(name+'.csv')

selected,dist=candidates()
assert Counter(selected.values())=={'neural':5,'stem':8,'prior':2,'control':4}
assert [list(r.values()) for r in table('peaks')]==[list(map(str,r)) for r in sorted(dist)]
assert {r['protein']:r['category'] for r in table('genes')}==selected
assert len(table('hashes'))==5 and len(table('intervals'))==76
assert all(re.fullmatch('[0-9a-f]{64}',r['sha256']) for f in ('hashes','intervals','followup') for r in table(f))
stage={(r['gene'],r['study']):r for r in table('stage')}
cage={(r['gene'],r['flank']):r for r in table('cage')}
assert len(stage)==38 and len(cage)==57
for (gene,study),r in stage.items():
    n=int(r['pairs'])
    assert n==(12 if study=='GSE67528' else 18)
    assert int(r['up'])+int(r['down'])<=n and int(r['base_positive'])<=n
    sign='up' if 3*int(r['up'])>=2*n else 'down' if 3*int(r['down'])>=2*n else 'mixed'
    assert sign==r['direction']
for r in table('combined'):
    g=r['gene']
    assert r['FANTOM5']==cage[g,'500']['direction']
    for proj in ('GSE67528','GSE106589'):
        assert r[proj]==stage[g,proj]['direction']
    same=len({r[k] for k in ('FANTOM5','GSE67528','GSE106589')})==1 and r['FANTOM5'] in ('up','down')
    assert r['same_direction']==(r['FANTOM5'] if same else '')
assert [r['gene'] for r in table('combined') if r['same_direction']=='up']==['MXI1']
assert sum(r['same_direction']=='down' and r['category']!='control' for r in table('combined'))==6
assert stage['MXI1','GSE67528']['up']=='12' and stage['MXI1','GSE106589']['up']=='15'
for w in ('100','500','1000'):
    sub=[r for r in table('followup') if r['flank']==w]
    assert len(sub)==4 and sum(float(r['fold'+str(i)])>1 for r in sub for i in range(1,4))==11
    assert all(float(r['median_day6'])<float(r['median_day12'])>float(r['median_day18']) for r in sub)
    rep=next(r for r in sub if r['series']=='L2')
    assert all(rep[k]==cage['MXI1',w][k] for k in ('fold1','fold2','fold3','median_day6','median_day12'))
assert len(table('association'))==60 and min(float(r['family_p']) for r in table('association'))>.05
assert all(float(r['family_p'])>=float(r['nominal_p']) for r in table('association'))
assert sum(int(r['count']) for r in table('background'))==16719
assert list(map(int,table('specificity')[0].values()))==[16519,2060,991,27]
assert len(table('sensitivity'))==16
for r in table('sensitivity'):
    a,b,c,d=[float(r[k]) for k in ('primary_rho','MXI1_marker_rho','outcome_marker_rho','adjusted_rho')]
    assert abs((a-b*c)/sqrt((1-b*b)*(1-c*c))-d)<.001
atlas=[r for r in rows('../brake/atlas.csv') if r['gene']=='MXI1']
assert len(atlas)==4 and all(float(r['iPSC'])<float(r['NPC'])<float(r['CN']) for r in atlas)
bind=table('binding')
assert len(bind)==30
for r in bind:
    p=int(r['start1'])
    assert max(0,int(r['peak_start0'])+1-p,p-int(r['peak_end']))==int(r['nearest_distance'])
    assert abs(int(r['summit1'])-p)==int(r['summit_distance'])
assert {r['site']:int(r['nearest_distance']) for r in bind if r['file']=='ENCFF255WJM' and r['chromosome']=='chrX'}=={'long':204,'near':486,'other':23550}
assert len(table('sources'))==12 and len(table('knockdown'))==8 and len(table('depth'))==4
for t in ('all','unique'):
    block=[r for r in table('knockdown') if r['track']==t]
    assert len(block)==4 and sum(float(r['A'])==0 for r in block)==3
    assert max(float(r['MXI1_TPM']) for r in block if r['treatment']=='siMXI1')<min(float(r['MXI1_TPM']) for r in block if r['treatment']=='control')
assert [int(r['A_bases']) for r in table('depth')]==[0,81,0,0]
assert all(int(r['shared_bases'])>0 and int(r['A_bases'])<5*129 for r in table('depth'))
print('RNA start candidate screen and MXI1 perturbation checks passed')

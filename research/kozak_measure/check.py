"""Check committed results offline."""
from pathlib import Path
import csv

def rows(name):
    p=Path(__file__).resolve().parent/(name+'.csv')
    with p.open() as f:
        return list(csv.DictReader(f))

pairs=rows('pairs')
ctx={r['context']:r for r in rows('contexts')}
assert len(ctx)==6 and all(not r['fig4_observed'] for r in ctx.values())
assert len(pairs)==len(set(r['assembly'] for r in pairs))==13
earlier={(r['dataset'],r['assembly']):r for r in rows('../evolution/frames')}
for seq,r in ctx.items():
    assert len(seq)==11 and seq[6:9]=='ATG' and seq[3]==r['minus3'] and seq[9]==r['plus4']
    assert int(r['features'])==(seq[3] in 'AG')+(seq[9]=='G')
    assert int(r['earlier_ATG'])==int('ATG' in seq[:6])
    assert int(r['lower95'])<=int(r['model'])<=int(r['upper95'])
    assert 0<float(r['percentile'])<100
for r in pairs:
    old=earlier[r['source'],r['assembly']]
    assert r['separation']==old['distance_to_A'] and r['stop_first_relative_to_A']==old['first_stop_relative_to_A_if_ATG']
    assert r['A'][6:]==old['A_DNA'][:5]
    for k,site in [('A','A'),('B','B_aligned')]:
        assert r[k+'_features']==ctx[r[site]]['features']
        assert r[k+'_model']==ctx[r[site]]['model']
main=[r for r in pairs if r['separation']=='106']
assert len(main)==10 and all(r['A_features']=='1' and r['B_features']=='0' for r in main)
assert all(r['A_model']=='92' and 47<=int(r['B_model'])<=51 for r in main)
assert sum(ctx[r['B_aligned']]['earlier_ATG']=='0' for r in main)==9
assert all(r['A']=='GGGGCCATGCA' for r in pairs)
same=[r for r in main if r['B_aligned']=='TTGCGGATGCG']
assert len(same)==7 and sum(r['group']=='ape' for r in same)==4 and sum(r['group']=='monkey' for r in same)==3
assert all((r['stop_first_relative_to_A']=='113')==(r['group']=='ape') for r in same)
for s,expected in [('GGGGCCATGCA',(92,85,101,73.466)),('TTGCGGATGCG',(50,46,54,12.778))]:
    assert tuple(float(ctx[s][k]) for k in ('model','lower95','upper95','percentile'))==expected
assert all(int(r['n'])==79 and .83<=float(r['squared_correlation'])<=1 for r in rows('validation'))
for source,n in [('Fig4_observed',79),('Table_S2',65536)]:
    subset=[r for r in rows('groups') if r['dataset']==source]
    assert len(subset)==4 and sum(int(r['n']) for r in subset)==n
assert rows('second_study')==[{'total_contexts':'9216','start_types':'9','AUG_contexts':'0'}]
print('Kozak reporter checks passed')

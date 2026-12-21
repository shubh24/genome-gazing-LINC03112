"""Offline comparisons with E014 and E045. Run from this directory."""
import csv
from pathlib import Path
from compare import PUMPS

ROOT = Path(__file__).resolve().parent

def table(name):
    with (ROOT / (name+'.csv')).open() as f:
        return list(csv.DictReader(f))

def group(name):
    return {(x['measure'],x['start'],x['end']):x for x in table(name)}

levels={(x['measure'],x['stage']):x for x in table('stages')}
change=group('change')
bg=group('background')
test=group('specificity')
assert len(levels)==len(change)==24
assert len(bg)==len(test)==15 and set(bg)==set(test)
assert all(int(r['up'])+int(r['down'])==12 for r in change.values())
for r in table('../sercacheck/donors'):
    if r['gene'] not in ('ATP2A2','LINC03112'): continue
    row=change[r['gene'],r['start'],r['end']]
    assert r['up']==row['up'] and r['down']==row['down']
    assert levels[r['gene'],r['start']]['median']==r['median_before']
    assert levels[r['gene'],r['end']]['median']==r['median_after']
for r in table('../neural/coverage_comparison'):
    if r['study']!='SRP056822' or r['metric'] not in ('recipe','shared'):continue
    row=change[r['metric'],r['start'],r['end']]
    assert r['increased']==row['up']
    assert levels[r['metric'],r['start']]['median']==r['median_start']
    assert levels[r['metric'],r['end']]['median']==r['median_end']
for k,r in test.items():
    assert r['A_coverage']==change[k]['rank_correlation_with_A']
    assert all(-1<=float(t)<=1 for t in list(r.values())[3:])
    assert int(bg[k]['controls'])==200 and 0<=int(bg[k]['at_least_as_positive'])<=int(bg[k]['comparable_correlations'])
    assert int(bg[k]['up_at_least_as_often'])<=200
    start=float(levels[k[:2]]['median'])
    assert float(bg[k]['min_baseline_TPM'])<=start<=float(bg[k]['max_baseline_TPM'])
assert all(levels[k,'Neuron']['at_least_one_TPM']=='12' for k in PUMPS.values())
assert [int(change[k,'iPSC','Neuron']['up']) for k in PUMPS.values()]==[2,11,12,12,12]
assert [bg[k,'iPSC','Neuron']['up_at_least_as_often'] for k in ('ATP2B2','ATP2B3','ATP2B4')]==['72','74','87']
print('Checked five pump RNA comparisons, 12 donor groups and the earlier A measurements.')

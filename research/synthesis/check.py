"""Check saved summaries. No public downloads required."""
import csv, re
from collections import Counter
from statistics import median

def read(file):
    with open(file+'.csv') as f:
        return list(csv.DictReader(f))

assert sum(int(x['runs']) for x in read('samples'))==186
changes=read('changes')
assert len(changes)==77
for x in changes:
    assert int(x['at_least_double'])<=int(x['up'])<=int(x['eligible'])<=int(x['paired'])
    assert float(x['omit_one_min'])<=float(x['median_fold'])<=float(x['omit_one_max'])
for study,n,up,fold,relative,adjacent in [
    ('GSE67528',12,8,'2.1985','1.1902','1.0288'),
    ('GSE106589',18,14,'2.1983','1.31','1.0408')]:
    d={x['denominator']:x for x in changes if x['study']==study and x['start']=='NPC' and x['numerator']=='A'}
    assert int(d['total']['eligible'])==n and int(d['total']['up'])==up
    assert [d[k]['median_fold'] for k in ('total','shared','after')]==[fold,relative,adjacent]

starts=read('starts')
assert [int(x['potential_amino_acids']) for x in starts]==[26,73,42,73,42,42]
for r in starts:
    assert int(r['start_base'])-int(r['stop_base'])==3*int(r['potential_amino_acids'])
    assert int(r['start_base'])+int(r['start_offset_from_A'])==2584154
peaks=read('peaks')
assert [int(p['marked_base']) for p in peaks]==[2584329,2584611,2609167]
assert starts[0]['first_base']==peaks[1]['marked_base']
assert all(r['exon_covers_A']=='0' for r in read('model'))
assert read('model')[0]['end']==peaks[2]['marked_base']
tables=read('tables')
assert Counter(r['type'] for r in tables)=={'RNA':12,'Ribo':12}
assert all(int(r['rows'])==79890 and int(r['lnckb'])==79885 for r in tables)

inputs=read('cage_inputs')
assert len(inputs)==len({tuple(r.values())[:5] for r in inputs})==192
assert all(re.fullmatch('[a-f0-9]{64}',r['sha256']) for r in inputs)
assert sum(r['intervals']=='no_chrom' for r in inputs)==24
samples=read('cage')
assert len(samples)==len({(r['line'],r['day'],r['repeat']) for r in samples})==48
for r in samples:
    assert sum(int(r[k+'_tags']) for k in ['near','long','other'])==int(r['X_peak_tags'])+int(r['Y_peak_tags'])
days=read('days')
assert len(days)==16
for d in days:
    sub=[r for r in samples if (r['line'],r['day'])==(d['line'],d['day'])]
    assert len(sub)==3
    for k in ['near','long','other','between','short_site']:
        assert int(d[k+'_tags'])==sum(int(r[k+'_tags']) for r in sub)
        assert abs(float(d[k+'_median_tpm'])-median(float(r[k+'_tpm']) for r in sub))<.000051
assert [(int(r['long_tags']),int(r['other_tags'])) for r in days if r['line']=='L2']==[(5,5),(52,71),(78,34),(54,35)]
assert [sum(int(r[k+'_tags']) for r in days if r['line']==lin for k in ('long','near','other'))
        for lin in ['L1','L2','L3','L4']]==[3,379,8,6]
widths=read('widths')
assert len(widths)==60
for row in widths:
    if row['line']=='L2':
        a,b,c,d=[int(row[k]) for k in ['long_d6','other_d6','long_d12','other_d12']]
        assert round(c*b/(d*a),4)==float(row['ratio_fold'])>1
        if row['extra_each_side']=='0':
            assert a<b and c>d
assert [int(r['X_tags'])+int(r['Y_tags']) for r in read('atlas_totals')]==[358,571,94,4]
print('RNA coverage, candidate starts and FANTOM5 checks passed')

overlap=read('overlap')
assert len(overlap)==len({(r['type'],r['condition_as_listed']) for r in overlap})==8
assert all(int(r['tables_matched_to_runs'])==3 for r in overlap)
for kind in ['RNA','Ribo']:
    assert sum(int(r['tables_matched_to_runs']) for r in overlap if r['type']==kind)==sum(t['type']==kind for t in tables)
with open('../../rawcheck/runs.csv') as f:
    early=[r for r in csv.DictReader(f) if r['species']=='Homo sapiens' and int(r['bytes'])<int(r['expected_bytes'])]
assert sum(int(r['earlier_partial_files']) for r in overlap)==len(early)==2
assert [(r['type'],r['condition_as_listed']) for r in overlap if int(r['earlier_partial_files'])]==[('Ribo','0h_KCl')]
print('GSE180240 study overlap check passed')

"""Verify the saved tables without network access."""
from pathlib import Path
import csv

here=Path(__file__).resolve().parent
def read(name):
    with (here/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))

stats={x['metric']:int(x['n'])for x in read('counts')}
assert stats['direct_rows']==stats['clean_rows']==42108 and stats['peptide_rows']==42484
assert stats['reviewed']==20414 and stats['second_rows']==3995
assert stats['protein_groups']==4367 and stats['clean_groups']==4262
assert all(stats[k]==0 for k in ['A_IL','A_exact','named_A_groups','second_LINC03112','reference_AL0','reference_AL1','reference_AL2','reference_AL3'])
rows=read('controls')
assert len({x['accession'] for x in rows})==len(rows)==151
m=[x for x in rows if x['category']!='soluble']
assert len(m)==stats['membrane']==149
for x in rows:
    assert 0<=int(x['unique_direct'])<=int(x['direct_peptides'])
    assert all(0<=int(x['f'+str(i)])<=10 for i in range(1,8))
    assert max(int(x['f'+str(i)])for i in range(1,7))<=int(x['pellet_brains'])<=10
    if x['category']=='soluble':assert x['f7']=='10'
for lo,hi,expected in [(1,42,(5,0,0,0)),(43,60,(25,5,0,1)),(61,100,(119,22,1,14))]:
    y=[x for x in m if lo<=int(x['length'])<=hi]
    assert (len(y),*(sum(int(x[k])>0 for x in y)for k in ('pellet_brains','f7','second_symbol')))==expected
unique={x['accession'] for x in m if int(x['unique_direct'])}
assert len(unique)==27 and sum(int(x['unique_direct'])>=2 for x in m)==19
assert sum(x['category']=='respiratory' for x in m)==15
assert sum(x['category']=='respiratory' and x['accession'] in unique for x in m)==11
assert min(int(x['length'])for x in m if x['accession'] in unique)==55
spans=read('span')
assert len(spans)==27 and {x['accession']for x in spans}==unique
assert sum(int(x['max_overlap'])>0 for x in spans)==18
assert sum(int(x['max_overlap'])>=19 for x in spans)==8
assert sum(int(x['entire_span'])for x in spans)==7
assert len(read('sources'))==5
print('Checked 42,108 published peptide sequences and 149 membrane controls in brain fractions.')

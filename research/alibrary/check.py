"""Check the saved table and the sequence comparisons without a network connection."""
from search import HERE, count, normal, targets
import csv

a,b=targets().values()
assert normal(' ACD* ')=='ACD'
assert count([a,'T'+a,a[1:],a[:-1]],a)[4:]==[1,1,2,3]
assert count(['Q'+b+'L',a],b)[4:]==[0,0,1,1]
assert count(['Q'+b+'L',a],a)[4:]==[1,1,1,1]
with (HERE/'coverage.csv').open() as f:
    rows=list(csv.DictReader(f))
assert len(rows)==4
for r in rows:
    assert int(r['length'])==len(targets()[r['query']])
    expected={'C':(11338,11261,10,55),'D':(11321,8071,4,180)}
    assert tuple(int(r[k]) for k in ['rows','unique_sequences','shortest','longest'])==expected[r['column']]
    assert int(r['equal_length'])=={('A','C'):136,('B','C'):0,('A','D'):126,('B','D'):2}[r['query'],r['column']]
    assert r['exact']==r['contained']==r['contained_without_first']=='0'
assert {(r['column'],r['query']) for r in rows}=={(c,t) for c in 'CD' for t in 'AB'}
print('E128 library coverage table and comparison controls agree')

"""Check the E111 frozen subset without network access."""
import csv
import hashlib
from collections import Counter
from pathlib import Path

def rows(name):
    with (Path(__file__).parent / (name+'.csv')).open() as stream:
        return list(csv.DictReader(stream))

s, m = rows('spectra'), rows('missing')
assert sorted(int(r['index']) for r in s+m)==list(range(299))
assert len(s)==82 and sum(int(r['agrees']) for r in s)==64
assert sum(bool(r['e102']) for r in s)==13
assert Counter(r['assignment'] for r in s+m)=={'actin':183,'ELLAVPDNYK':54,'unassigned':62}
assert Counter(r['assignment'] for r in s)=={'actin':54,'ELLAVPDNYK':6,'unassigned':22}
assert hashlib.sha256(b''.join(bytes.fromhex(r['sha256']) for r in s)).hexdigest()==rows('../amixture/inputs')[0]['sha256_of_concatenated_record_digests']
scores=rows('scores')
assert len(scores)==len({(r['index'],r['mode'],r['model']) for r in scores})==82*6
for r in scores:
    assert int(r['passes'])==int(int(r['breaks'])>=6 and float(r['intensity'])>=.15)
a=[r for r in scores if r['model']=='A' and r['mode']=='main']
assert len(a)==82 and not any(int(r['passes']) or int(r['wins']) for r in a)
assert {r['ions'] for r in a}<={'','y1+1'}
ac=[r for r in scores if r['model']==r['assignment']=='actin' and r['mode']=='main']
assert sum(int(r['wins']) for r in ac)==54
assert sum(int(r['passes']) for r in ac)==50
assert {int(r['index']) for r in rows('outliers')}=={22,29,49,57,101}
assert not any(int(r['A_wins']) for r in rows('broader') if r['mode']=='main')
print('E111 verified the 82 spectra, 217 missing records and E112 overlap.')

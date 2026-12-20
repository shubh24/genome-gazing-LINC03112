"""Use a second search algorithm on saved candidate pairs. Do not save sequences."""
import csv, re, sys, hashlib
from pathlib import Path
from collections import Counter
from count import measure

D = Path(__file__).resolve().parent
genome = (D/'../mouse/window.txt').read_text().strip()
a = genome[3000:3129]
def rev(s):
    complement = {'A':'T','T':'A','C':'G','G':'C','N':'N'}
    return ''.join(complement[x] for x in reversed(s))
def pattern(words):
    return re.compile('|'.join(words+[rev(x) for x in words]))
scan = {f'A{k}':pattern([a[j:j+k] for j in range(130-k)]) for k in (30,40,60,90,129)}
join = pattern([genome[3160:3172]+genome[b:b+12] for b in (3772,3776)]+[genome[3883:3895]+genome[4078:4090]])
first = pattern([genome[3151:3172]+genome[b:b+21] for b in (3772,3776)])
def test():
    # No match across the boundary between mates. Both mates can match.
    assert not measure('N'*135+a[:30]+'N'*135)[0]
    for offset in range(100):
        seq = a[offset:offset+30]
        for s in (seq,rev(seq)):
            assert measure(s+'N'*270)[0]=={'A30'}
            assert not measure('N'*271+s[:29])[0]
    assert 'A129' in measure((a+'N'*21)*2)[0]
    assert 'A_join' in measure(a+'N'*21+genome[3160:3172]+genome[3772:3784]+'N'*126)[0]
def check(path,row):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==row['pairfile_sha256']
    counts = Counter()
    seen = set()
    for line in path.open():
        s = line.split()[2]
        reads = s[:150]+'|'+s[150:]
        if scan['A30'].search(reads):
            seen.add(s)
            counts.update(k for k,p in scan.items() if p.search(reads))
            if first.search(reads):
                counts['A_first21']+=1
                if scan['A129'].search(reads):counts['A129_first21']+=1
            if join.search(reads): counts['A_join']+=1
    counts['distinct']=len(seen)
    for key in [*scan,'A_join','A_first21','A129_first21','distinct']:
        assert int(row[key])==counts[key], (path,key,counts[key],row[key])
if __name__=='__main__':
    test()
    print('Boundary and orientation tests passed')
    if len(sys.argv)>1:
        rows=list(csv.DictReader((D/'counts.csv').open()))
        for row in rows:
            name=row['run']+'.pairs'
            path,=[Path(p)/name for p in sys.argv[1:] if (Path(p)/name).is_file()]
            check(path,row)
        print('Verified matching pairs for',len(rows),'runs')

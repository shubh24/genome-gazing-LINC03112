"""Make paired stop and earlier windows from the E116 selection."""
import gzip,csv
from reference import WORK,save,sequences
from collections import defaultdict

pairs=defaultdict(set)
for r in csv.DictReader(open('../afishreading/end_pairs.csv')):
    pairs[r['chrom']].add(int(r['stop_first_letter'])-1)
assert sum(map(len,pairs.values()))==2016
ok=defaultdict(set)
for r in csv.reader(gzip.open(WORK/'danRer7.ref.gz','rt'),delimiter='\t'):
    if not r[1].startswith('NM_') or r[3]!='+':continue
    c=r[2]
    p=int(r[7])-3
    if p not in pairs[c]:continue
    exons=list(zip(*[map(int,t.strip(',').split(',')) for t in r[9:11]]))
    if any(i<=p-267 and j>=p+27 for i,j in exons):
        ok[c].add(p)
rows=[]
for c,seq in sequences():
    for p in sorted(ok[c]):
        dna=seq[p-267:p+27].decode()
        assert dna[267:270] in ('TGA','TAA','TAG')
        if 'N' in dna:continue
        rows.append([len(rows),'end',c,-267,p+1,dna])
with (WORK/'pairrefs').open('w') as f:
    for r in rows: f.write('\t'.join(map(str,r))+'\n')
print('Eligible pairs',len(rows))

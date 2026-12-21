"""Check the reference sizes of proteins in the deposited match reports."""
from pathlib import Path
import hashlib,csv,gzip,sys
from collections import Counter
D=Path(sys.argv[1]); ref=Path(sys.argv[2])
assert hashlib.sha256(ref.read_bytes()).hexdigest()=='4d15a4f2c5ed0eba1fa20b82ed4dcbcb7891510ff22bb874cbf51204311e1ece'
counts=Counter()
for f in D.glob('batch*.csv'):
 for r in csv.DictReader(f.open()):counts[r['accession']]+=1
assert sum(counts.values())==88746
sizes={}
for entry in gzip.open(ref,'rt').read().split('>sp|')[1:]:
 accession=entry.split('|')[0]
 if accession in counts:sizes[accession]=len(''.join(entry.splitlines()[1:]))
match=Counter()
for k in counts:
 label=('unmapped' if k not in sizes else '1-50' if sizes[k]<=50
        else '51-100' if sizes[k]<=100 else '101+')
 match[label]+=1
with open('size.csv','w',newline='') as f:
 w=csv.writer(f,lineterminator='\n');w.writerow(['amino_acids','accessions'])
 for label in ['1-50','51-100','101+','unmapped']:w.writerow([label,match[label]])
print('matched accessions',len(sizes),'of',len(counts),'minimum',min(sizes.values()),'unmapped rows',sum(counts[x] for x in counts if x not in sizes))

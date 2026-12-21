"""Compare the table accessions to the original ENA study and early file check."""
import csv, hashlib, sys
from collections import Counter

with open(sys.argv[1]) as f:
    ena = list(csv.DictReader(f, delimiter='\t'))
with open('tables.csv') as f:
    tables = {r['sample']:r['type'] for r in csv.DictReader(f)}
with open('../../rawcheck/runs.csv') as f:
    early = {r['run'] for r in csv.DictReader(f) if r['species']=='Homo sapiens'
             and int(r['bytes']) < int(r['expected_bytes'])}

assert len(ena)==len(tables)==len({r['run_accession'] for r in ena})==24
assert {r['sample_alias'] for r in ena}==set(tables)
assert {r['study_accession'] for r in ena}=={'PRJNA747247'}
assert early=={'SRR15175564','SRR15175565'}
total, reused = Counter(), Counter()
for r in ena:
    kind, condition = r['sample_title'].rsplit('_rep',1)[0].split('_',1)
    assert tables[r['sample_alias']]==kind
    total[kind,condition]+=1
    reused[kind,condition]+=int(r['run_accession'] in early)
assert len(total)==8 and set(total.values())=={3}
assert sum(reused.values())==reused['Ribo','0h_KCl']==2
with open('overlap.csv','w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['type','condition_as_listed','tables_matched_to_runs','earlier_partial_files'])
    for k in sorted(total):
        w.writerow([*k,total[k],reused[k]])
fields=['run_accession','study_accession','sample_alias','sample_title']
content=''.join(sorted('\t'.join(r[k] for k in fields)+'\n' for r in ena))
print(hashlib.sha256(content.encode()).hexdigest())

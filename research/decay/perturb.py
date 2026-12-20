"""Check if indexed experiments have enough join reads for a direct test."""
import csv,re,sys
from collections import Counter
with open(sys.argv[1]) as f:
    rows=[r for r in csv.DictReader(f,delimiter='\t') if re.search(r'UPF1|UPF2|SMG6|SMG7|SMG1|nonsense.mediated',r['title']+' '+r['attrs'],re.I)]
with open('screen.csv','w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('study run marker all_joins'.split())
    for r in sorted(rows,key=lambda r:r['run']):
        w.writerow([r[k] for k in ['study','run','marker','all']])
print(len(rows),len(set(r['study'] for r in rows)),Counter(r['marker'] for r in rows),Counter(r['all'] for r in rows))

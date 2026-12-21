"""Upper counts across allowed offsets, conditional on the observed exact inserts."""
import csv
from collections import defaultdict

observed=defaultdict(lambda:defaultdict(int))
with open('matches.csv') as f:
    for r in csv.DictReader(f):
        if r['trim']=='5' and r['valid']=='1':
            observed[r['run']][int(r['left']),int(r['insert_length'])]+=int(r['count'])
with open('bounds.csv','w') as f:
    out=csv.writer(f,lineterminator='\n')
    out.writerow(['run','condition','reads','inserts','starts'])
    for run,a in observed.items():
        for name,condition in [
            ('all',lambda p,L:True),
            ('includes_36',lambda p,L:p<=105 and p+L>=108),
            ('possible_P27_41',lambda p,L:p+10<123 and p+20>=78),
            ('possible_P35',lambda p,L:p+10<105 and p+20>=102),
            ('possible_P35_at_least_25',lambda p,L:p+10<105 and p+20>=102 and L>=25),
            ('possible_P35_frame',lambda p,L:p+10<=102 and p+20>=102),
            ('possible_A35',lambda p,L:p+10<102 and p+20>=99)]:
            b={k:v for k,v in a.items() if condition(*k)}
            out.writerow([run,name,sum(b.values()),len(b),len({p for p,L in b})])

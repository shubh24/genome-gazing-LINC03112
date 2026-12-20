from collections import Counter
import csv
rows=list(csv.DictReader(open('../../fullrat/matches.csv')))
prefix={int(l.split()[0]) for l in open('SRR9596299.target')}
assert prefix=={int(r['record']) for r in rows if int(r['record'])<=19666465}
with open('tail.csv','w') as o:
 w=csv.writer(o);w.writerow('section offset n codon35 codon36 top27_41 max'.split())
 for group in ['prefix','tail','full']:
  for offset in [14,15,16]:
   c=Counter((int(r['reference_start_zero_based'])-int(r['read_start_zero_based'])+offset)//3+1 for r in rows if group=='full' or (int(r['record']) in prefix)==(group=='prefix'))
   m=max(c[k] for k in range(27,42))
   w.writerow([group,offset,sum(c.values()),c[35],c[36],' '.join(str(k) for k in range(27,42) if c[k]==m),m])

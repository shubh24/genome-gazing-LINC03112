from itertools import islice
from collections import Counter
from pathlib import Path
import csv
with open('calibration.csv','w') as o,open('peaks.csv','w') as z:
 w=csv.writer(o);w.writerow('run tag_position start_controls best_offset peak second_peak used'.split())
 v=csv.writer(z);v.writerow('run filter site count codon35 window27_41 highest_codons maximum'.split())
 for f in sorted(Path('.').glob('*.control')):
  ctrl=set(tuple(l.split()) for l in islice(open(f),15000));offset={}
  for t0,n in Counter(t for k,g,d,t,s in ctrl if k=='1').most_common():
   peak=Counter(-int(d) for k,g,d,t,s in ctrl if k=='1' and t==t0)
   (k,c),(_,b)= (peak.most_common(2)+[(0,0)])[:2]
   ok=n>=150 and c>=1.4*b and 11<=k<=20
   if ok:offset[int(t0)]=k
   w.writerow([f.stem,t0,n,k,c,b,ok])
  items=[]
  for n,x,y,m,s in map(str.split,open(f.stem+'.target')):
   t=s.find('ATCGTA',27)
   if t in offset:items.append((s,int(y)-int(x)+offset[t]))
  print(f.stem,offset)
  for mode,a in [('all',items),('distinct',set(items))]:
   for site,delta in [('P',0),('A',3)]:
    c=Counter((p+delta)//3+1 for s,p in a)
    region=range(27,42);mx=max(c[k] for k in region)
    v.writerow([f.stem,mode,site,len(a),c[35],sum(c[k] for k in region),' '.join(str(k) for k in region if c[k]==mx) if mx else '',mx])

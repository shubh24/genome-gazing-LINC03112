from t2t import *
from pathlib import Path
from collections import Counter
import csv
g=seq('OZ077248.1',492540-1500,492540+1500)
assert g[1500:1629]==ref+'TGA'
ref=g[1500:1629]
alt=seq('OZ077256.1',88906900-1500,88906900+1500)
db={r['run_accession']:r for r in csv.DictReader(open('mouse.tsv'),delimiter='\t')}
with open('mouse_location.csv','w') as out:
 w=csv.writer(out);w.writerow(['run','stage','pairs','30','40','full_read','both_reads','distinct_both','both_per100M','other_locus_30'])
 for f in sorted(Path('.').glob('*.confirmed')):
  dist=Counter();both=[];other=0
  for l in open(f):
   s=l.split()[2];h=len(s)//2
   a=[t for u in [s[:h],s[h:]] for t in [u,rc(u)]]
   k=max([k for k in (21,25,30,40) if any(t[j:j+k] in ref for t in a for j in range(h-k+1))])
   loc=sum(any(t in g for t in a[q:q+2]) for q in [0,2])
   alt_hit=any(t[j:j+30] in alt for t in a for j in range(h-29))
   other+=alt_hit
   if k>=30 and alt_hit:print("ambiguous",f,n)
   dist[k,loc]+=1
   if loc==2:both.append(s)
  print(f,dist)
  n=int(db[f.stem]['read_count'])
  w.writerow([f.stem,db[f.stem]['sample_title'],n]+[sum(v for (k,i),v in dist.items() if k>=cut) for cut in (30,40)]+[sum(v for (k,i),v in dist.items() if i),len(both),len(set(both)),round(len(both)*1e8/n,2),other])

import csv,json
from pathlib import Path
r=json.load(open('region.json'))['dna'].upper().translate(str.maketrans('ACTG','TGAC'))[::-1]
assert Path('status.txt').read_text().splitlines()[-1]=='total 380608536'
with open('summary.csv','w') as f:
 w=csv.writer(f); w.writerow(['record','reference_start_raw_zero_based','longest_exact_in_ORF','longest_exact_anywhere','near_match_in_ORF_25nt','dedup_group'])
 groups={}
 for line in open('candidates.tsv'):
  n,d,s=line.split();d=int(d)
  def longest(lo,hi):
   v=''.join('1' if lo<=i+d<hi and b==r[i+d+60] else '0' for i,b in enumerate(s))
   return max(map(len,v.split('0')))
  near=any(0<=d+i<=104 and sum(a!=b for a,b in zip(s[i:i+25],r[d+i+60:d+i+85]))<=1 for i in range(len(s)-24))
  w.writerow([n,d,longest(0,129),longest(-60,189),near,groups.setdefault(s,len(groups)+1)])

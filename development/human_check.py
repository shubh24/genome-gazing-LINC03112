from human import *
from collections import Counter
# Remove the read adapter and check a conservative interior window for a 21-letter match.
flank=rc(sub(2584026-51,2584154+51))
shared=rc(last)
def trimmed(s):
 i=s.rfind('AGATCG')
 return s[3:i-10] if i>=34 else ''
def full(s,t,a,b):
 p=t.find(s)
 return any(s[i:i+21] in t[a:b] for i in range(len(s)-20))
with open('human_check.csv','w') as out:
 w=csv.writer(out);w.writerow(['sample','reads','recipe_trimmed','shared_trimmed','ratio','recipe_per100M','shared_per100M','recipe_distinct_trimmed','shared_distinct_trimmed'])
 for f in sorted(Path('.').glob('SRR56*.hits')):
  rows=[trimmed(s) for n,m,s in map(str.split,open(f)) if int(m)&9]
  a=[s for s in rows if full(s,flank,51,180)]
  b=[s for s in rows if full(s,shared,0,len(shared))]
  n=int(db[f.stem]['read_count'])
  row=[f.stem,n,len(a),len(b),round(len(a)/len(b),3),round(len(a)*1e8/n,3),round(len(b)*1e8/n,3),len(set(a)),len(set(b))]
  print(row);w.writerow(row)

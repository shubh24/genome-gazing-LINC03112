from align import *
import hashlib
rows=list(csv.DictReader(open('linked.csv')))
with open('anchors.csv','w') as f:
 w=csv.writer(f);w.writerow('run record hash A_longest first_exon_end second_exon last_exon acceptor772_score acceptor776_score'.split())
 for id in sorted({r['run'] for r in rows}):
  match={r['record']:r for r in rows if r['run']==id and 'A' in r['feature_set']}
  for n,_,_,s in map(str.split,open(id+'.hits')):
   if n not in match:continue
   r=match[n]
   if r['direction']=='-':s=rc(s)
   def longest(x):
    return max([k for k in range(1,len(x)+1) if any(x[j:j+k] in s for j in range(len(x)-k+1))]+[0])
   vals=[longest(x) for x in (ref,g[3129:3172],g[3776:3895],g[4078:4207])]
   scores=[align(g[3000:3172]+g[q:3895]+g[4078:4350],s)[0] for q in [3772,3776]]
   w.writerow([id,n,hashlib.sha256(s.encode()).hexdigest(),*vals,*scores]);print(id,n,vals,scores)

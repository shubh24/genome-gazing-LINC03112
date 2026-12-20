from align import *
from collections import Counter
rows=list(csv.DictReader(open('linked.csv')))
with open('crosscheck.csv','w') as out:
 w=csv.writer(out);w.writerow('run record A_span perfect_129 terminal_left terminal_right exact_across_join1 exact_across_join2 full_chain_identity'.split())
 for r in rows:
  if not all(k in r['feature_set'] for k in ['A','join1','join2']):continue
  n=r['record'];id=r['run']
  s=next(l.split()[3] for l in open(id+'.hits') if l.startswith(n+' '))
  if r['direction']=='-':s=rc(s)
  q=int(r['best_first_acceptor'])-489541
  model=g[3000:3172]+g[q:3895]+g[4078:4350]
  j=172;k=j+3895-q
  def overlap(p):
   return max(i for i in range(51) if model[p-i:p+i] in s)
  z=align(model,s);assert z[0]==int(r['chain_score'])
  w.writerow([id,n,int(r['recipe_end'])-int(r['recipe_start']),int(ref in s),z[3],len(s)-z[4],overlap(j),overlap(k),z[7]])

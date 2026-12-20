from longreads import *
from collections import Counter
def fit(target,query):
 # Semi-global. Align entire target to substring of read.
 n=len(query);last=[0]*(n+1);trace=[]
 for i,x in enumerate(target,1):
  t=[1];a=[-3*i]
  for j,y in enumerate(query,1):
   diag=last[j-1]+(2 if x==y else -3);up=last[j]-3;left=a[-1]-3
   best=max(diag,up,left);a.append(best);t.append(0 if best==diag else 1 if best==up else 2)
  trace.append(t);last=a
 i=len(target);j=last.index(max(last));bases=['-']*i;insert=['']*(i+1)
 while i>0:
  d=trace[i-1][j]
  if d==2:insert[i]=query[j-1]+insert[i]
  if d==0:bases[i-1]=query[j-1]
  if d!=1:j-=1
  if d!=2:i-=1
 return bases,insert
ids=[r['record'] for r in rows if r['recipe_start']=='0' and r['recipe_end']=='129' and 'join2' in r['feature_set'] and int(r['chain_start'])<=10]
seqs=[]
for n in ids:
 s=reads[n];z=align(ref,s)
 assert z[1:3]==(0,129)
 seqs.append(s[z[3]:z[4]])
def call(template,save=False):
 answers=[fit(template,s) for s in seqs];out='';details=[]
 for i,b in enumerate(template):
  bases=Counter(a[i] for a,h in answers);ins=Counter(h[i] for a,h in answers)
  v,num=bases.most_common(1)[0];w,count=ins.most_common(1)[0]
  winner=v if num>len(ids)/2 else '?'
  out+=(w if count>len(ids)/2 else '?')+winner.replace('-','')
  details.append([i+1,b,*[bases[x] for x in 'ACGT-'],winner,bases[b],len(ids)-ins[''],dict(ins)])
 if save:
  with open('consensus.csv','w') as f:
   z=csv.writer(f);z.writerow('position reference A C G T deletion call support inserted_before insertion_strings'.split());z.writerows(details)
  print(ids,Counter(r[8] for r in details),'substitutions',sum(sum(r[2:6])-r[8] for r in details),'deletion',sum(r[6] for r in details),'insertions',sum(r[9] for r in details),'disagreements',[(r[0],r[1],r[7]) for r in details if r[1]!=r[7]])
 return out
main=call(ref,True)
with open('template_check.csv','w') as f:
 z=csv.writer(f);z.writerow('template length consensus_length majority_reference_matches gaps_in_consensus insertions_in_consensus unresolved'.split())
 for n,t in zip(ids,seqs):
  s=call(t)
  b,h=fit(ref,s);row=[n,len(t),len(s),sum(x==y for x,y in zip(b,ref)),b.count('-'),sum(map(len,h)),s.count('?')];z.writerow(row);print(row)

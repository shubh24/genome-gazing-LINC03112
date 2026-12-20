from splice import *
with open('depth.csv','w') as out:
 w=csv.writer(out)
 w.writerow(['run','k','mode','A','middle119','late129','late300','downstream_join'])
 for f in sorted(Path('.').glob('*.pairs')):
  data=[]
  for line in open(f):
   n,flag,s=line.split();h=len(s)//2;data.append((rc(s[:h]),s[h:]))
  for k in [30,40]:
   markers=[]
   for a,b in [(0,129),(776,895),(1100,1229),(1100,1400)]:
    t=g[3000+a:3000+b];markers.append(set(t[i:i+k] for i in range(len(t)-k+1)))
   for mode,rows in [('all',data),('distinct',set(data))]:
    counts=Counter()
    for x,y in rows:
     km={t[j:j+k] for t in (x,y) for j in range(len(t)-k+1)}
     for i,marker in enumerate(markers):
      if not km.isdisjoint(marker):counts[i]+=1
     if (895,1078) in set(split(x))|set(split(y)):counts[4]+=1
    w.writerow([f.stem,k,mode,*[counts[i] for i in range(5)]])

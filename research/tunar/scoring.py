import bisect,math,random,collections
from collections import Counter
aa=dict(zip('ACDEFGHIKLMNPQRSTVWY',[71.037114,103.009185,115.026943,129.042593,147.068414,57.021464,137.058912,113.084064,128.094963,113.084064,131.040485,114.042927,97.052764,128.058578,156.101111,87.032028,101.047679,99.068414,186.079313,163.063329]))
proton=1.00727647
water=18.010565

def calc(a,z,peaks):
 matched=set();cuts=set();ions=[]
 total=sum(a)+water
 for j in range(1,len(a)):
  pre=sum(a[:j])
  for kind,v in [('b',pre),('y',total-pre)]:
   for ch in range(1,min(3,z)):
    m=v/ch+proton
    k=bisect.bisect_left(peaks,[m-.30])
    if k<len(peaks) and peaks[k][0]<=m+.30 and k not in matched:
     cuts.add(j);matched.add(k);ions.append(kind+str(j if kind=='b' else len(a)-j)+'+'+str(ch))
 f=sum(peaks[k][1] for k in matched)/sum(x[1] for x in peaks)
 return round(f+len(cuts)/(len(a)-1),5),len(cuts),round(f,4),','.join(ions)

def score(a,z,peaks):
 pe=sorted(sorted(peaks,key=lambda p:-p[1])[:50])
 v,n,f,_=calc(a,z,pe)
 ok=n>=max(5,math.ceil(.60*(len(a)-1))) and f>=.15
 tail=''
 if ok:
  random.seed(111)
  tail=(1+sum(calc(random.sample(a[:-1],len(a)-1)+[a[-1]],z,pe)[0]>=v for _ in range(499)))/500
 return [n,len(a)-1,f,v,int(ok),tail,int(ok and tail<=.01)]

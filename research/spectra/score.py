from stream import *
from collections import Counter
import random
random.seed(111)
def score(s,peaks,z):
 total=sum(mass[a] for a in s)+T+W
 prefix=T
 matched=set();breaks=set();series=[]
 for j,c in enumerate(s[:-1],1):
  prefix+=mass[c]
  for kind,m in [('b',prefix),('y',total-prefix)]:
   for ch in range(1,min(z,3)):
    mz=m/ch+H
    k=bisect.bisect_left(peaks,(mz-0.5,))
    if k<len(peaks) and peaks[k][0]<=mz+0.5:
     if k not in matched:
      matched.add(k);breaks.add(j)
      series.append(kind+str(j if kind=='b' else len(s)-j)+'+'+str(ch))
 frac=sum(peaks[k][1] for k in matched)/sum(t[1] for t in peaks) if peaks else 0
 return (len(breaks)/(len(s)-1)+frac,len(breaks),round(frac,4),','.join(series))
def decoys(s):
 random.seed("LINC03112:"+s)
 d=set()
 for i in range(1500):
  t=''.join(random.sample(s[:-1],len(s)-1))+s[-1]
  if t.replace('I','L')!=s.replace('I','L'):d.add(t)
  if len(d)==499:break
 return sorted(d)
out=[];counts=Counter()
for f in sorted(Path().glob('*.jsonl')):
 for l in open(f):
  scan,z,mz,cands,raw=json.loads(l)
  pp=sorted(struct.iter_unpack('>ff',base64.b64decode(raw)))
  pp=sorted(sorted(pp,key=lambda p:-p[1])[:50])
  for s,iso,ppm in cands:
   counts[pep[s]]+=1
   val,n,frac,seq=score(s,pp,z)
   passed=n>=max(5,math.ceil((len(s)-1)*0.6)) and frac>=0.15
   tail=None
   if passed:
    d=decoys(s)
    tail=round((1+sum(score(t,pp,z)[0]>=val for t in d))/(len(d)+1),4)
   out.append([pep[s],s,f.name.split('.')[0],scan,z,iso,ppm,n,len(s)-1,frac,round(val,4),passed,tail,seq])
with open('scores.csv','w') as f:
 w=csv.writer(f);w.writerow(['target','peptide','file','scan','charge','isotope','ppm','breaks','possible','fraction_top50','score','passes_screen','shuffle_tail','ions']);w.writerows(out)
print('candidate counts',counts)
print('passing',Counter(x[0] for x in out if x[11] and x[12]<=0.01))
for label in ('A','B'):
 print(label,'top',sorted([x[:13] for x in out if x[0]==label],key=lambda x:-x[10])[:2])

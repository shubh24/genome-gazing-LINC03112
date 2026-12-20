from pathlib import Path
from collections import Counter,defaultdict
import csv
g=Path('window.txt').read_text()
def rc(s):return s.translate(str.maketrans('ACGT','TGCA'))[::-1]
def split(t):
 if t in g:return
 p=g.find(t[:12]);q=g.find(t[-12:])
 if p<0 or q<0:return
 while p>=0:
  q=g.find(t[-12:],p+len(t)+8)
  while q>=0:
   for i in range(12,len(t)-11):
    b=q-(len(t)-12-i)
    if g[p+i:p+i+2]=='GT' and g[b-2:b]=='AG' and t[:i]==g[p:p+i] and t[i:]==g[b:b+len(t)-i]:
     yield (p+i-3000,b-3000)
   q=g.find(t[-12:],q+1)
  p=g.find(t[:12],p+1)
if __name__=='__main__':
 for f in sorted(Path('.').glob('*.pairs')):
  c=Counter();pairs=Counter();d=Counter();n=0
  with open(f.stem+'.local','w') as out:
   for line in f.open():
    r,flag,s=line.split();h=len(s)//2
    x,y=rc(s[:h]),s[h:]
    a,b=g.find(x),g.find(y)
    if a>=0 and b>=0 and 0<a-b<3000:pairs[(b-3000)//100,(a-3000)//100]+=1
    if a>=0 or b>=0:n+=1
    if a>=0:d[(a-3000)//100]+=1
    if b>=0:d[(b-3000)//100]+=1
    j=set(split(x))|set(split(y));c.update(j)
    if j or a>=0 or b>=0:print(r,x,y,a-3000,b-3000,j,file=out)
  print(f,n,c.most_common(12),d.most_common(12),pairs.most_common(7))

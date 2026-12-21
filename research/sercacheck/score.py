"""Score the saved mass spectra, then compare other sequences."""
import sys,json,csv
from pathlib import Path
samples=json.loads((Path(sys.argv[1])/'samples.json').read_text())
import math,random
from masses import aa,water,proton,variants,targets,calc
tolerance=float(sys.argv[3])
assert tolerance in (.3,.5)
import gzip,re,collections
bins=collections.defaultdict(set)
q={}
for i,h,pp in samples:
 p,m,z,isot,err,r=h
 a=next(a for a in variants(p) if abs(sum(a)+water-m)<.001)
 pe=sorted(pp[:50])
 score=calc(a,z,pe,tolerance)
 key=(i+1,r[0])
 q[key]=(z,score,pe,p,r[1])
 for iso in range(3):
  actual=(r[1]-proton)*z-iso*1.003355
  for j in range(int(actual*.999979),int(actual*1.000021)+1):bins[j].add((key,actual,iso))
results=collections.defaultdict(list)
seen=set()
def process(p,acc,ma,mod):
 for key,actual,iso in bins.get(int(ma),()):
  if abs(ma/actual-1)>20e-6:continue
  if (p,mod,key) in seen:continue
  seen.add((p,mod,key))
  z,score,pe,orig,mz=q[key]
  a=[aa[c]+(57.021464 if c=='C' else 0)+(15.994915 if k==mod else 0) for k,c in enumerate(p)]
  v,n,f,ions=calc(a,z,pe,tolerance)
  results[key].append((v,acc,p,mod,iso,round((actual/ma-1)*1e6,3),n,f,ions))
aaf=aa.copy()
aaf['C']+=57.021464
for elem in gzip.open(sys.argv[2],'rt').read().split('>sp|')[1:]:
 lines=elem.splitlines();s=''.join(lines[1:]);acc=lines[0].split('|')[0]
 seqs=re.split('(?<=[RK])(?!P)',s)
 for i0 in range(len(seqs)):
  p=''
  for s0 in seqs[i0:i0+3]:
   p+=s0
   if len(p)<6 or len(p)>30 or 'X' in p or 'U' in p:continue
   ma=water+sum(map(aaf.__getitem__,p))
   process(p,acc,ma,-1)
   if 'M' in p:
    for j,c in enumerate(p):
     if c=='M':process(p,acc,ma+15.994915,j)
def equivalent(a,b):
 return a.replace('I','L')==b.replace('I','L')
rows=[]
for i,h,pp in samples:
 p,m,z,isot,err,r=h
 key=(i+1,r[0])
 _,(v,n,f,ions),pe,_,_=q[key]
 a=next(a for a in variants(p) if abs(sum(a)+water-m)<.001)
 ok=n>=max(5,math.ceil((len(p)-1)*.6)) and f>=.15
 tail=None
 if ok:
  random.seed(111)
  tail=(sum(calc(random.sample(a[:-1],len(a)-1)+[a[-1]],z,pe,tolerance)[0]>=v for _ in range(499))+1)/500
 best=sorted([b for b in results[key] if not equivalent(p,b[2])],reverse=True)
 label='A' if p in targets else 'TUNAR' if 'ITSENDEDR' in p or p.startswith('EESVL') else 'pump'
 survives=ok and tail<=.01 and (not best or v>best[0][0])
 rows.append(dict(file=i+1,scan=r[0],label=label,peptide=p,neutral_mass=m,charge=z,isotope=isot,ppm=err,
                  score=v,cuts=n,intensity=f,initial=int(ok),shuffle_tail=tail,
                  competitors=len(best),best_id=best[0][1] if best else '',best_sequence=best[0][2] if best else '',
                  best_score=best[0][0] if best else '',survives=int(survives),tolerance=tolerance))
with open('scores.csv' if tolerance==.5 else 'strict.csv','w',newline='') as f:
 w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
 w.writeheader()
 w.writerows(rows)
for k in ['A','TUNAR','pump']:
 r=[x for x in rows if x['label']==k]
 print(k,len(r),sum(x['initial'] for x in r),sum(x['initial'] and x['shuffle_tail']<=.01 for x in r),sum(x['survives'] for x in r))

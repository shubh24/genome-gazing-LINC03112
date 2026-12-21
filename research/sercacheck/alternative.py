"""Stress test of one exploratory brain match. No new protein assignment."""
import csv,gzip,sys,math
from pathlib import Path
from masses import aa,water,proton,variants,calc
reference=Path(sys.argv[1])
p=Path(sys.argv[2])/'OVII03997.mgf'
import hashlib
assert hashlib.sha256(reference.read_bytes()).hexdigest()=='4d15a4f2c5ed0eba1fa20b82ed4dcbcb7891510ff22bb874cbf51204311e1ece'
file=next(r for r in csv.DictReader(open('../brainserca/files.csv')) if r['file']==p.name)
assert hashlib.sha1(p.read_bytes()).hexdigest()==file['sha1']
with p.open() as f:
 for line in f:
  if 'scan=3760"' in line:break
 else:raise ValueError()
 peaks=[]
 for line in f:
  if line.startswith('PEPMASS='):mz=float(line.split('=')[1].split()[0])
  if line.startswith('CHARGE='):assert line.strip()=='CHARGE=3+'
  if line[:1].isdigit():peaks.append(list(map(float,line.split()[:2])))
  if line.startswith('END IONS'):break
peaks=sorted(sorted(peaks,key=lambda x:-x[1])[:50])
assert abs(mz-407.856231689453)<1e-6
query='VITSENDEDR'
test=list(variants(query))[1]
def save(name,header,rows):
 with open(name+'.csv','w',newline='') as f:
  w=csv.writer(f,lineterminator='\n');w.writerow(header.split());w.writerows(rows)
save('tolerance','mass_tolerance score cuts intensity ions',[[t,*calc(test,3,peaks,t)] for t in (.5,.3,.15,.05,.02)])
target=calc(test,3,peaks,.3)[0]
fixed=aa.copy()
fixed['C']+=57.021464
# Include any contiguous substring. Cysteine fixed. Allow N-terminal acetylation and one methionine oxidation.
total=(mz-proton)*3
windows=[total-j*1.003355-water for j in range(3)]
margin=25e-6*total
lo=windows[-1]-margin
hi=windows[0]+margin
seen=set()
results=[]
def look(s,acc,acet,ox):
 shift=acet*42.010565+ox*15.994915
 low=lo-shift
 high=hi-shift
 mass=0.
 start=0
 for stop,ch in enumerate(s,1):
  mass+=fixed[ch]
  while mass>high:
   mass-=fixed[s[start]];start+=1
  if mass<low or stop-start<6:continue
  for j,m in enumerate(windows):
   if abs(mass+shift-m)>margin:continue
   seq=s[start:stop]
   left=start==0 or (s[start-1] in 'RK' and s[start]!='P')
   right=stop==len(s) or (s[stop-1] in 'RK' and s[stop]!='P')
   ends=int(left)+int(right)
   if seq.replace("I","L")==query.replace("I","L"):continue
   for k in ([j for j,x in enumerate(seq) if x=='M'] if ox else [-1]):
    if (seq,ends,acet,k) in seen:continue
    seen.add((seq,ends,acet,k))
    a=[fixed[x]+(42.010565 if i==0 and acet else 0)+(15.994915 if i==k else 0) for i,x in enumerate(seq)]
    v,n,f,ions=calc(a,3,peaks,.3)
    results.append([ends,acc,seq,j,round(1e6*(mass+shift-m)/total,4),v,n,f,ions,acet,k+1,int(n>=max(5,math.ceil(.6*(len(seq)-1))) and f>=.15)])
for entry in gzip.open(reference,'rt').read().split('>sp|')[1:]:
 info,*seq=entry.splitlines()
 s=''.join(seq)
 if set(s)<=set(aa):
  for acet in (0,1):
   for ox in (0,1):look(s,info.split('|')[0],acet,ox)
summary=[]
for ends in (2,1,0):
 a=[r for r in results if r[0]==ends]
 b=[r for r in a if r[5]>target]
 summary.append([ends,len(a),len(b),sum(x[-1] for x in b),max(r[5] for r in a)])
save('expanded','tryptic_ends candidates above_target above_and_pass best_score',summary)
print(summary)
save('best','tryptic_ends example_accession sequence isotope ppm score cuts intensity ions acetyl oxidation_position passes', [r for ends in (2,1,0) for r in sorted((r for r in results if r[0]==ends),key=lambda x:-x[5])[:4]])

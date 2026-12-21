"""Check intact masses and fragmentation patterns in original FE65 peak lists."""
import bisect,math,random,hashlib,json,csv,time,sys,re,concurrent.futures as cf
from pathlib import Path
D=Path(sys.argv[1])
aa=dict(zip('ACDEFGHIKLMNPQRSTVWY',[71.037114,103.009185,115.026943,129.042593,147.068414,57.021464,137.058912,113.084064,128.094963,113.084064,131.040485,114.042927,97.052764,128.058578,156.101111,87.032028,101.047679,99.068414,186.079313,163.063329]))
H=1.00727647
W=18.010565
def variant(seq):
 for cam in ([0,57.021464] if 'C' in seq else [0]):
  for ox in ([0,15.994915] if 'M' in seq else [0]):
   for acet in ([0,42.010565] if seq.startswith(('MQ','MV','VITSEN')) else [0]):
    a=[aa[k]+(cam if k=='C' else ox if k=='M' else 0)+(acet if j==0 else 0) for j,k in enumerate(seq)]
    yield a,'+'.join(t for t,b in [('C57',cam),('M16',ox),('N42',acet)] if b) or 'none'
def score(a,z,peaks,tol=.30):
 keys=set();cuts=set();total=sum(a)+W;prefix=0
 for i,x in enumerate(a[:-1],1):
  prefix+=x
  for m in (prefix,total-prefix):
   for charge in range(1,min(z,3)):
    target=m/charge+H
    j=bisect.bisect_left(peaks,(target-tol,))
    if j<len(peaks) and peaks[j][0]<=target+tol and j not in keys:
     keys.add(j);cuts.add(i)
 f=sum(peaks[j][1] for j in keys)/sum(y for x,y in peaks) if peaks else 0
 return round(f+len(cuts)/(len(a)-1),5),len(cuts),round(f,4)
def screen(a,z,peaks,tol):
 v,n,f=score(a,z,peaks,tol)
 passed=n>=max(5,math.ceil(.6*(len(a)-1))) and f>=.15
 tail=None
 if passed:
  gen=random.Random(111)
  tail=(sum(score(gen.sample(a[:-1],len(a)-1)+[a[-1]],z,peaks,tol)[0]>=v for _ in range(499))+1)/500
 return v,n,f,passed,tail
def read(name):return list(csv.DictReader(open(name)))
samples={r['run']:r for r in read('samples.csv')}
published=read('published.csv')
groups={'LINC03112':['MQSLISPVTK','AILVALFIFAILLILYVILWYICR','DVDCDHGI'],
        'TUNAR':['MVITSENDEDR','EESVLAMLGIIGTILNLIVIIFVYIYTTL','VITSENDEDR'],
        'SERCA2':sorted({r['seq'] for r in published if r['accession']=='P16615'}),
        'FE65':['SLGWVEMTEEELAPGR'],'APP':['VESLEQEAANER'],'actin':['GYSFTTTAER']}
queries=sorted((sum(a)+W+iso*1.003355,group,p,mod,a,iso) for group,x in groups.items() for p in x for a,mod in variant(p) for iso in range(3))
def scan(row,extension='.hits.json'):
 p=D/row['file'];run=p.stem
 data=p.read_bytes()
 assert hashlib.sha1(data).hexdigest()==row['sha1'],p
 found=[];n=0;unusable=0
 for block in data.split(b'BEGIN IONS')[1:]:
  n+=1
  zline=re.search(rb'CHARGE=(\d+)\+',block)
  if not zline:
   unusable+=1;continue
  z=int(zline[1])
  if z<2:
   unusable+=1;continue
  mz=float(re.search(rb'PEPMASS=([\d.]+)',block)[1])
  neutral=(mz-H)*z
  j=bisect.bisect_left(queries,(neutral*.99997,))
  while j<len(queries):
   m,group,seq,mod,a,iso=queries[j];j+=1
   if m>neutral*1.00003:break
   ppm=1e6*(mz/(m/z+H)-1)
   if abs(ppm)>25:continue
   scanid=int(re.search(rb'scan=(\d+)',block)[1])
   peaks=sorted(sorted([tuple(map(float,x.split()[:2])) for x in block.splitlines() if x[:1].isdigit()],key=lambda x:-x[1])[:50])
   v,k,f,pas,tail=screen(a,z,peaks,.30)
   alt=screen(a,z,peaks,.5) if abs(ppm)<=10 else [None]*5
   published_mass=any(r['seq']==seq and int(r['charge'])==z and abs(float(r['mz'])-mz)<.0002 for r in published)
   found.append(dict(run=run,scan=scanid,group=group,peptide=seq,mod=mod,z=z,mz=mz,iso=iso,ppm=round(ppm,4),cuts=k,fraction=f,score=v,passes=pas,tail=tail,
                     alternate_score=alt[0],alternate_passes=alt[3],alternate_tail=alt[4],published_mz=published_mass,peaks=peaks))
 assert n>0 and n==data.count(b'END IONS')
 result=dict(**samples[run],spectra=n,excluded=unusable,hits=found)
 (D/(run+extension)).write_text(json.dumps(result))
 print(run,n,'spectra',len(found),'candidates',flush=True)
def write(name,rows):
 with open(name,'w',newline='') as f:
  w=csv.DictWriter(f,list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
if __name__=='__main__':
 manifest=[r for r in read('files.csv') if r['file'].endswith('.mgf')]
 assert len(manifest)==60
 tasks={}
 with cf.ThreadPoolExecutor(2) as ex:
  for _ in range(1400):
   for r in manifest:
    p=D/r['file']
    if p.stem in tasks or not p.exists() or p.stat().st_size!=int(r['bytes']):continue
    if (D/(p.stem+'.hits.json')).exists():tasks[p.stem]=None
    else:tasks[p.stem]=ex.submit(scan,r)
   for t in tasks.values():
    if t and t.done():t.result()
   if len(tasks)==60 or '--watch' not in sys.argv: break
   time.sleep(4)
  for t in tasks.values():
   if t:t.result()
 runs=[];hits=[]
 for key in sorted(tasks):
  x=json.loads((D/(key+'.hits.json')).read_text())
  for h in x.pop('hits'):h.pop('peaks');hits.append(h)
  runs.append(x)
 assert len(runs)==60,'Incomplete coverage'
 write('runs.csv',runs)
 write('candidates.csv',hits)

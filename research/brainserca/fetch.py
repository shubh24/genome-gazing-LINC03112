"""Read PXD000437. Keep the original MGF peak lists and peptide reports outside Git."""
import json,csv,sys,hashlib,time,subprocess as sp,concurrent.futures as cf
from pathlib import Path
D=Path(sys.argv[1]);D.mkdir(exist_ok=True)
base='https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD000437/files?pageSize=100&page='
def retrieve(url,p,n=None):
 for k in range(6):
  if p.exists() and (n==None or p.stat().st_size==n):return
  status=sp.run(['curl','-fsSL','-C','-','--connect-timeout','30','--speed-time','40','--speed-limit','4000',url,'-o',p]).returncode
  if status==0:return
  time.sleep(k+1)
 raise ValueError(url)
if not Path('files.csv').exists():
 data={}
 for i in range(10):
  p=D/(str(i)+'.json');retrieve(base+str(i),p)
  x=json.load(p.open());data.update({r['fileName']:r for r in x})
  if len(x)<100:break
 with open('files.csv','w',newline='') as f:
  w=csv.writer(f,lineterminator='\n');w.writerow(('file','bytes','sha1','url'))
  for k,r in sorted(data.items()):
   if not k.endswith(('.mgf','.psms.sc.csv','.dat')):continue
   url=next(a['value'] for a in r['publicFileLocations'] if a['value'].startswith('ftp://')).replace('ftp://','https://')
   w.writerow((k,r['fileSizeBytes'],r['checksum'],url))
def load(r):
 p=D/r['file']
 if p.name.endswith('.dat'):return
 n=int(r['bytes'])
 retrieve(r['url'],p,n)
 assert p.stat().st_size==n
 with p.open('rb') as f:matches=hashlib.file_digest(f,'sha1').hexdigest()==r['sha1']
 if not matches:
  from repair import fix
  fix(p)
  with p.open('rb') as f:assert hashlib.file_digest(f,'sha1').hexdigest()==r['sha1'],p
 print(p.name,'OK',flush=True)
if __name__=='__main__':
 rows=list(csv.DictReader(open('files.csv')))
 todo=sorted(rows,key=lambda r:(r['file'].endswith('.mgf'),int(r['bytes'])))
 with cf.ThreadPoolExecutor(7) as ex:
  tasks=[ex.submit(load,r) for r in todo]
  for t in cf.as_completed(tasks):
   if t.exception():print('error',repr(t.exception()),flush=True)
 assert not any(t.exception() for t in tasks)

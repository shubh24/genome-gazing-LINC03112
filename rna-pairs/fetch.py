import json,hashlib,subprocess as sp,shutil,time,concurrent.futures
from pathlib import Path
def fetch(i):
 a='SRR56809'+str(i)
 d=json.load(open(a+'.json'))['result'][0]['files'][0]
 url='https://sra-pub-run-odp.s3.amazonaws.com/sra/'+a+'/'+a
 assert d['name']==a and any(t['link']==url for t in d['locations'])
 p=Path(a+'.part') if not Path(a).exists() else Path(a)
 for j in range(12):
  n=p.stat().st_size if p.exists() else 0
  print(time.ctime(),a,n,d['size'],flush=True)
  if n==d['size']:break
  assert n<d['size'] and p.name.endswith('.part')
  if shutil.disk_usage('.').free<d['size']-n+8*1024**3:raise RuntimeError('Insufficient space')
  if sp.call(['curl','-fsSL','--connect-timeout','20','--speed-limit','65536','--speed-time','90','-C','-','-o',str(p),url]):time.sleep(8)
 assert p.stat().st_size==d['size']
 with p.open('rb') as h:assert hashlib.file_digest(h,'md5').hexdigest()==d['md5']
 if p.name!=a:p.rename(a)
 print(time.ctime(),a,'verified',flush=True)
with concurrent.futures.ThreadPoolExecutor(2) as pool:
 jobs=[pool.submit(fetch,n) for n in [15,19,23,16,24,20]]
 for j in jobs:j.result()

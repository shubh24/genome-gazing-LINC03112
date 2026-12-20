import subprocess as sp,hashlib,time,json,concurrent.futures
from pathlib import Path
def get(i):
 r='SRR533994'+str(i)
 f=Path(r+'.json')
 if not f.exists():sp.run(['curl','--retry','3','-fsSL','https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve?acc='+r,'-o',str(f)],check=True)
 m=json.loads(f.read_text())['result'][0]['files'][0];assert m['name']==r
 p=Path(r+'.part')
 print(r,m['size'],flush=True)
 if Path(r).exists():return
 for _ in range(10):
  if p.exists() and p.stat().st_size==m['size']:break
  sp.run(['curl','-fsSL','-C','-','--speed-time','100','--speed-limit','10000','-o',str(p),'https://sra-pub-run-odp.s3.amazonaws.com/sra/'+r+'/'+r])
  time.sleep(1)
 assert p.stat().st_size==m['size']
 with p.open('rb') as h:assert hashlib.file_digest(h,'md5').hexdigest()==m['md5']
 p.rename(r);print(r,'verified',flush=True)
with concurrent.futures.ThreadPoolExecutor(4) as pool:
 jobs=[pool.submit(get,i) for i in (1,3,5,0,2,4)]
 for j in jobs:j.result()

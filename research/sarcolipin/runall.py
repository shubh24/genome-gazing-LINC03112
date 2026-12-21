from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess as sp, time
def run(d):
 print(time.asctime(),'starting',d,flush=True)
 assert not (Path(d)/'md.log').exists()
 with open(d+'/runner.log','w') as f:
  ret=sp.run(['sh','runner.sh',d],stdout=f,stderr=f).returncode
 print(time.asctime(),'finished',d,ret,flush=True)
 return ret
with ThreadPoolExecutor(3) as pool:
 codes=list(pool.map(run,['sln0','scr0','sln90','scr90','sln180','scr180','sln270','scr270']))
assert not any(codes)

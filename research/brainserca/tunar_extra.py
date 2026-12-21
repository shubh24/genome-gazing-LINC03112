"""Run a separate test of the missed cleavage seen in a different TUNAR experiment."""
import scan as s
from scan import D,sys,Path,read,write,json,time
from concurrent.futures import ThreadPoolExecutor
target='MVITSENDEDRGGQEK'
s.queries=sorted((sum(a)+s.W+iso*1.003355,'TUNAR',target,mod,a,iso)
                 for a,mod in s.variant(target) for iso in range(3))
files=[r for r in read('files.csv') if r['file'].endswith('.mgf')]
done={}
with ThreadPoolExecutor(2) as pool:
 for _ in range(600):
  for r in files:
   key=Path(r['file']).stem
   if key in done or not (D/(key+'.hits.json')).exists():continue
   if (D/(key+'.extra.json')).exists():done[key]=None
   else:done[key]=pool.submit(s.scan,r,'.extra.json')
  if len(done)==60 or '--watch' not in sys.argv:break
  time.sleep(5)
 for t in done.values():
  if t:t.result()
assert len(done)==60
hits=[]
for key in sorted(done):
 r=json.load((D/(key+'.extra.json')).open())
 assert r['spectra']==json.load((D/(key+'.hits.json')).open())['spectra']
 for h in r['hits']:h.pop('peaks');hits.append(h)
write('tunar_extra.csv',hits)

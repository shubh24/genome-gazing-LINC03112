"""Run here. Supply a temporary directory for downloads and scans."""
from pathlib import Path
import csv,hashlib,subprocess as sp,sys,json,time,concurrent.futures as cf
root=Path(sys.argv[1]);root.mkdir(exist_ok=True,parents=True)
data={r['run_accession']:r for r in csv.DictReader(open('../gse222464/runs.tsv'),delimiter='\t')}
order=[23025039,23025036,23025038,23025035,23025037,23025034,23025033,23025031,23025032,23025030,24219248,24219246,24219247,24219245]
def fetch(number):
 run='SRR'+str(number);p=root/run
 f=root/(run+'.json')
 if not f.exists():sp.run(['curl','-fsSL','--retry','4','https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve?acc='+run,'-o',str(f)],check=True)
 meta,=[x for x in json.loads(f.read_text())['result'][0]['files'] if x['name']==run]
 url='https://sra-pub-run-odp.s3.amazonaws.com/sra/'+run+'/'+run
 print(run,meta['size'],flush=True)
 if run in sys.argv[2:]:
  for _ in range(240):
   if p.stat().st_size==meta['size']:break
   time.sleep(5)
 for _ in range(5):
  if p.exists() and p.stat().st_size==meta['size']:break
  sp.run(['curl','-fsSL','-C','-','--retry','3','--speed-time','60','--speed-limit','25000',url,'-o',str(p)])
 assert p.stat().st_size==meta['size']
 with p.open('rb') as h:assert hashlib.file_digest(h,'md5').hexdigest()==meta['md5']
 print(run,'verified',flush=True)
 return run,meta['size'],meta['md5'],url
def scan(run):
 if not (root/(run+'.stats.json')).exists():
  sp.run([sys.executable,'../gse222464/run.py',str(root/run)],check=True)
with cf.ThreadPoolExecutor(7) as download,cf.ThreadPoolExecutor(3) as work:
 tasks=[download.submit(fetch,i) for i in order]
 scans=[]
 with open('manifest.csv','w',newline='') as h:
  w=csv.writer(h,lineterminator='\n');w.writerow(['run','bytes','md5','url'])
  for task in cf.as_completed(tasks):
   if task.exception(): print(task.exception(),flush=True);continue
   row=task.result();w.writerow(row);h.flush()
   scans.append(work.submit(scan,row[0]))
 for s in scans:s.result()
 assert len(scans)==14

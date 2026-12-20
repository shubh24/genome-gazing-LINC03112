from pathlib import Path
import csv,hashlib,subprocess as sp,concurrent.futures,shutil,sys
base=Path('/tmp/linc-mouse-isoforms')
base.mkdir(exist_ok=True)
src=Path('../../development').resolve()
data=list(csv.DictReader(open('../archives.csv')))[:6]
db={r['run_accession']:r for r in csv.DictReader(open(src/'mouse.tsv'),delimiter='\t')}
def run(i):
 row=data[i];r=Path(row['path']).name
 assert r=='SRR533994'+str(i)
 p=base/r
 if Path(r+'.pairs').exists():return
 if shutil.disk_usage(base).free<25*2**30:raise RuntimeError('space')
 if not p.exists() or p.stat().st_size<int(row['bytes']):
  sp.run(['curl','--retry','3','--speed-time','60','--speed-limit','30000','-fsSL','-C','-','-o',str(p),row['download']],check=True)
 with p.open('rb') as h:assert hashlib.file_digest(h,'md5').hexdigest()==row['verified_md5']
 print(r,'verified',flush=True)
 with open(r+'.partial','w') as o,open(r+'.progress','w') as log:
  process=sp.Popen(['vdb-dump',str(p),'-C','READ','-f','tab'],stdout=sp.PIPE)
  q=sp.run([str(src/'pairscan'),'window.keys'],stdin=process.stdout,stdout=o,stderr=log)
  process.stdout.close();assert process.wait()==q.returncode==0
 assert Path(r+'.progress').read_text().splitlines()[-1]=='total '+db[r]['read_count']
 Path(r+'.partial').rename(r+'.pairs')
 print(r,'scanned',flush=True)
with concurrent.futures.ThreadPoolExecutor(3) as pool:list(pool.map(run,map(int,sys.argv[1:])))

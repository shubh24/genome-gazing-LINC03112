"""Check metadata before running the shared scanner. --wait is for downloads in progress."""
import csv,hashlib,json,subprocess,sys,time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
folder=Path(sys.argv[1]).resolve()
folder.mkdir(parents=True,exist_ok=True)
def scan(r):
    path=folder/r['run']
    if '--wait' in sys.argv:
        until=time.monotonic()+7200
        while not path.exists() or path.stat().st_size<int(r['bytes']):
            assert time.monotonic()<until,path
            time.sleep(5)
    elif not path.exists() or path.stat().st_size<int(r['bytes']):
        subprocess.run(['curl','-fLsS','--retry','3','-C','-','-o',str(path),r['url']],check=True)
    assert path.stat().st_size==int(r['bytes'])
    with path.open('rb') as f:assert hashlib.file_digest(f,'md5').hexdigest()==r['md5'],path
    print('Verified',path.name,flush=True)
    subprocess.run([sys.executable,'../gse222464/run.py',str(path)],check=True)
    info=json.loads(path.with_suffix('.stats.json').read_text())
    assert info['pairs']==int(r['pairs'])
    return [r['run'],r['bytes'],r['md5'],info['pairs'],info['candidates'],info['pairfile_sha256']]
with ThreadPoolExecutor(max_workers=4 if '--wait' in sys.argv else 1) as pool:
    rows=list(pool.map(scan,csv.DictReader(open('manifest.csv'))))
with open('verified.csv','w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('run bytes md5 pairs candidates pairfile_sha256'.split())
    w.writerows(rows)

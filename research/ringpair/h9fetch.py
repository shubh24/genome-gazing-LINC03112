from pathlib import Path
import csv,sys,subprocess as sp,json,hashlib,concurrent.futures
d=Path(sys.argv[1]).resolve()
d.mkdir(exist_ok=True,parents=True)
def get(i):
    run=f'SRR274080{i}'
    m=d/(run+'.json')
    if not m.exists():sp.run(['curl','-fsSL','--retry','3','https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve?acc='+run,'-o',str(m)],check=True)
    r,=[x for x in json.loads(m.read_text())['result'][0]['files'] if x['name']==run]
    url='https://sra-pub-run-odp.s3.amazonaws.com/sra/'+run+'/'+run
    p=d/run
    for _ in range(5):
        if p.exists() and p.stat().st_size==r['size']:break
        sp.run(['curl','-fsSL','--retry','3','--speed-time','60','--speed-limit','20000','-C','-',url,'-o',str(p)])
    assert p.stat().st_size==r['size']
    with p.open('rb') as f:assert hashlib.file_digest(f,'md5').hexdigest()==r['md5']
    print(run,'verified',flush=True)
    return [run,r['size'],r['md5'],url]
with concurrent.futures.ThreadPoolExecutor(6) as pool,open('h9_manifest.csv','w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['run','bytes','md5','url'])
    for t in concurrent.futures.as_completed([pool.submit(get,i) for i in [68,69,70,80,81,82]]):
        w.writerow(t.result())
        f.flush()

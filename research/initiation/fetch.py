"""Fetch the six public SRA runs. Supply a scratch directory with sufficient space."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
import hashlib,json,shutil,subprocess,sys,time,os
root=Path(sys.argv[1]).resolve()
root.mkdir(exist_ok=True)
def curl(url, *args):
    return subprocess.check_output(['curl','-fsSL','--connect-timeout','10','--max-time','150','--retry','5','--retry-all-errors',*args,url])
def info(k):
    meta=root/(k+'.json')
    if not meta.exists():
        raw=curl('https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve?acc='+k)
        assert json.loads(raw)['result'][0]['status']==200
        meta.write_bytes(raw)
    return next(r for r in json.loads(meta.read_bytes())['result'][0]['files'] if r['name']==k and r['type']=='sra')
def md5(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f,'md5').hexdigest()
def get(k):
    start=time.time()
    m=info(k)
    n=m['size']
    folder=root/(k+'.chunks')
    folder.mkdir(exist_ok=True)
    path=root/k
    if path.exists():
        assert path.stat().st_size==n and md5(path)==m['md5']
        return
    url='https://sra-pub-run-odp.s3.amazonaws.com/sra/'+k+'/'+k
    print('start',k,n,m['md5'],flush=True)
    step=32000000
    chunks=list(range(0,n,step))
    def block(i):
        p=folder/str(i)
        end=min(i+step,n)
        if p.exists() and p.stat().st_size==end-i:return
        tmp=p.with_suffix('.partial')
        h=curl(url,'-D','-','-o',str(tmp),'-r',f'{i}-{end-1}')
        if f'content-range: bytes {i}-{end-1}/{n}' not in h.decode().lower() or tmp.stat().st_size!=end-i:
            raise RuntimeError((k,i,tmp.stat().st_size))
        tmp.replace(p)
    with ThreadPoolExecutor(4) as pool:
        for j,f in enumerate(as_completed([pool.submit(block,i) for i in chunks]),1):
            f.result()
            if j%10==0:print(k,j,len(chunks),round(time.time()-start),flush=True)
    tmp=root/(k+'.building')
    with tmp.open('wb') as out:
        for i in chunks:
            with (folder/str(i)).open('rb') as src:shutil.copyfileobj(src,out,1024*1024)
    assert tmp.stat().st_size==n and md5(tmp)==m['md5']
    tmp.rename(path)
    print('verified',k,round(time.time()-start),flush=True)
    for i in chunks:(folder/str(i)).unlink()
    folder.rmdir()
if __name__=='__main__':
    assert shutil.disk_usage(root).free>30_000_000_000
    with ThreadPoolExecutor(2) as pool:
        jobs=[pool.submit(get,'SRR191650'+str(i)) for i in [70,65,68,66,69,67]]
        for job in as_completed(jobs):
            job.result()

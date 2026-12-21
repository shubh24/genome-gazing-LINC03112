"""Transfer the selected matching pair in ranges. Verify the deposited SHA-1."""
import json
import hashlib
import time
import sys
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from fetch import API, get

def choose(p):
    get(API,p/'files.json')
    data=json.load(open(p/'files.json'))
    rows={r['fileName'][-6:-4]:r for r in data if r['fileName'].endswith('.raw')}
    assert len(rows)==70
    _,k=min((rows[k+'3']['fileSizeBytes']+rows[k+'7']['fileSizeBytes'],k) for k in sorted(set(i[0]for i in rows)))
    return [rows[k+i] for i in ('3','7')]

def run(p):
    rows=choose(p)
    jobs=[]
    for f,r in zip('37',rows):
        url=next(x['value']for x in r['publicFileLocations'] if x['name']=='FTP Protocol').replace('ftp://','https://')
        prefix=p/f'prefix{f}'
        get(url,prefix,0,1048576)
        n=r['fileSizeBytes']
        dest=p/f'F{f}.raw'
        if not dest.exists():
            with dest.open('wb') as out:
                out.truncate(n)
                out.seek(0)
                out.write(prefix.read_bytes())
        assert dest.stat().st_size==n
        for x in range(1048576,n,64000000):
            jobs.append((x,f,min(n,x+64000000),url,dest))
    def receive(item):
        x,f,end,url,dest=item
        w=p/f'chunk_{f}_{x}'
        done=p/f'done_{f}_{x}'
        if done.is_file():
            with dest.open('rb') as g:
                g.seek(x)
                if hashlib.sha256(g.read(end-x)).hexdigest()==done.read_text():return
        get(url,w,x,end)
        block=w.read_bytes()
        with dest.open('r+b') as d:
            d.seek(x)
            assert d.write(block)==len(block)
        done.write_text(hashlib.sha256(block).hexdigest())
        w.unlink()
        print(time.strftime('%H:%M:%S'),f,x,'received',len(block),flush=True)
    with ThreadPoolExecutor(max_workers=8) as pool:
        list(pool.map(receive,sorted(jobs)))
    for f,r in zip('37',rows):
        dest=p/f'F{f}.raw'
        with dest.open('rb') as stream:
            assert hashlib.file_digest(stream,'sha1').hexdigest()==r['checksum']
        with dest.open('rb') as stream:
            print(f,dest.stat().st_size,hashlib.file_digest(stream,'sha256').hexdigest(),flush=True)
if __name__=='__main__':
    run(Path(sys.argv[1]))

"""Retrieve the E102 Scan table alone in resumable sections. No RAW files."""
import hashlib
import json
import subprocess
import sys
import time
import zlib
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'../afractions'))
from pair import get, API
URL='https://ftp.pride.ebi.ac.uk/pride/data/archive/2022/05/PXD027456/txt.zip'
BEGIN,SIZE,WIDTH=5742490842,343590950,8000000

def load(p):
    p.mkdir(exist_ok=True,parents=True)
    get(API,p/'files.json')
    assert len([r for r in json.loads((p/'files.json').read_text()) if r['fileName'].endswith('.raw')])==70
    def one(off):
        a=BEGIN+off
        target=min(SIZE-off,WIDTH)
        out=p/f'block_{off}'
        head=p/f'h_{off}'
        for attempt in range(110):
            n=out.stat().st_size if out.exists() else 0
            if n==target:return out
            assert n<target
            stop=min(target,n+2000000 if off in (0,32000000) or attempt>0 else n+target)
            span=f'{a+n}-{a+stop-1}'
            res=subprocess.run(['curl','-fsSL','--range',span,'--max-filesize',str(stop-n),'--connect-timeout','15','--max-time','120','-D',str(head),URL],capture_output=True)
            if res.stdout and 'content-range: bytes '+span+'/' in head.read_text().lower():
                assert len(res.stdout)<=stop-n
                with out.open('ab') as f:f.write(res.stdout)
                if out.stat().st_size==target:
                    print(off,'done',flush=True)
                    return out
                print(off,'read',len(res.stdout),flush=True)
                continue
            print(off,'retry',attempt+1,res.returncode,flush=True)
            time.sleep(min(3,0.5+0.2*attempt))
        raise RuntimeError(off)
    with ThreadPoolExecutor(max_workers=6) as pool:parts=list(pool.map(one,range(0,SIZE,WIDTH)))
    inflater=zlib.decompressobj(-15)
    sha=hashlib.sha256()
    for path in parts:sha.update(inflater.decompress(path.read_bytes()))
    assert inflater.eof and sha.hexdigest() in (ROOT/'../afractions/source.csv').read_text()
    print('Verified scan table',sha.hexdigest())

if __name__=='__main__':load(Path(sys.argv[1]))

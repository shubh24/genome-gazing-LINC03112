"""Resume failed blocks with smaller range requests. Stop the first transfer before this step."""
from concurrent.futures import ThreadPoolExecutor
import subprocess,sys,time
from pathlib import Path
from fetch import main

def resume(root):
    url='https://ftp.pride.ebi.ac.uk/pride/data/archive/2020/01/PXD016552/MaxQuant_Output.zip'
    total=115663294
    missing=[k for k in range(0,total,4000000) if not (root/f'block_{k}').exists()]
    def one(k):
        target=min(total-k,4000000)
        part=root/f'block_{k}.part'
        pos=part.stat().st_size if part.exists() else 0
        for n in range(40):
            if pos==target:
                part.replace(root/f'block_{k}')
                return
            length=min(target-pos,800000 if n<6 else 300000)
            req=f'{k+pos}-{k+pos+length-1}'
            header=root/f'header_{k}'
            res=subprocess.run(['curl','-fsSL','--connect-timeout','6','--max-time','20','--speed-limit','10000','--speed-time','6','--max-filesize',str(length),'--range',req,'-D',str(header),url],capture_output=True)
            if res.stdout and f'content-range: bytes {req}/{total}' in header.read_text().lower():
                assert len(res.stdout)<=length
                with part.open('ab') as out:out.write(res.stdout)
                pos+=len(res.stdout)
                print(k,pos,flush=True)
            else:time.sleep(.8)
        raise RuntimeError(k)
    with ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(one,reversed(missing)))
    main(root)
if __name__=='__main__':resume(Path(sys.argv[1]))

"""Check public fragment peaks by a unique spectrum identifier (USI)."""
import concurrent.futures
import json
import subprocess
import sys
from pathlib import Path
from urllib.parse import quote

def select(p):
    from pair import choose
    chosen={Path(r['fileName']).stem.encode() for r in choose(p)}
    hits={k.encode():v for k,v in json.loads((p/'run_hits.json').read_text()).items()}
    files={Path(j['fileName']).stem.encode()for j in json.load(open(p/'files.json'))if j['fileName'].endswith('.raw')}
    jobs=[]
    for nom,r in hits.items():
        if nom.endswith(b' (1)'): continue
        source,=[f for f in files if nom.endswith(f)]
        subset=[]
        for scan,z,m,i,g,err,iso,status,seq in r:
            if iso or abs(err)>5:continue
            if g.startswith('A_'):
                priority=0 if g!='A_start' and status=='unassigned' else 1 if source in chosen else 3 if status=='unassigned' and source[-1:] in (b'3',b'7') else 5
            elif source in chosen and status=='same' and g in ('UQCR11','GAPDH','LDHA'):
                if g in subset:continue
                subset.append(g)
                priority=2
            elif source not in chosen and source.endswith(b'3') and status=='same' and g=='UQCR11':
                priority=3
            else:continue
            jobs.append((priority,source.decode(),scan,z,m,i,g,err,status,seq))
    return sorted(jobs)
def retrieve(p,level,minimum=0):
    folder=p/'proxi'
    folder.mkdir(exist_ok=True)
    def download(r):
        priority,key,scan=r[:3]
        if priority>level or priority<minimum:return
        usi=f'mzspec:PXD027456:{key}:scan:{scan}'
        url='https://www.ebi.ac.uk/pride/proxi/archive/v0.1/spectra?usi='+quote(usi)+'&resultType=full'
        out=folder/f'{key}_{scan}.json'
        if out.is_file():return
        res=subprocess.run(['curl','-fsSL','--connect-timeout','10','--max-time','70','--retry','1','--retry-all-errors','--max-filesize','500000',url],capture_output=True)
        try:
            data=json.loads(res.stdout)[0]
            assert data['status']=='READABLE'
            assert data['usi']==usi
            assert len(data['mzs'])==len(data['intensities'])>0
        except Exception:
            print('unavailable',priority,res.returncode,len(res.stdout),flush=True)
            return
        out.write_bytes(res.stdout)
        print('readable',priority,len(data['mzs']),flush=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(download,select(p)))
if __name__=='__main__':retrieve(Path(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]) if len(sys.argv)>3 else 0)

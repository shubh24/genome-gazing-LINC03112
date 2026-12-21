"""Read only the selected PXD016552 spectra, if public peak records are available."""
import json,sys,subprocess,time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import quote
from screen import table
from spectra import decode

def usi(r):
    return f"mzspec:PXD016552:{r['run']}:scan:{r['scan']}"

def request(root):
    jobs=json.load((root/'jobs.json').open())
    def one(i):
        r=jobs[i]
        k=usi(r)
        path=root/f'spectrum_{i}.json'
        if path.exists():
            decode(path.read_bytes(),k)
            return (i,1,'ok')
        url='https://www.ebi.ac.uk/pride/proxi/archive/v0.1/spectra?usi='+quote(k)+'&resultType=full'
        for n in range(2):
            t=subprocess.run(['curl','-sSL','--connect-timeout','8','--max-time','23','--max-filesize','750000','-w','%{http_code}',url],capture_output=True)
            status=t.stdout[-3:].decode(errors='replace')
            raw=t.stdout[:-3]
            if t.returncode: status='curl_'+str(t.returncode)
            if status=='200':
                try:
                    decode(raw,k)
                    path.write_bytes(raw)
                    return (i,1,'ok')
                except (AssertionError,ValueError,TypeError,KeyError):
                    status='no_valid_spectrum'
            if status in ('400','404','410','429','no_valid_spectrum'):break
            time.sleep(0.7)
        return(i,0,status)
    with ThreadPoolExecutor(max_workers=3) as pool:
        result=[]
        for row in pool.map(one,range(len(jobs))):
            print(*row,flush=True)
            result.append(row)
    table('available','index ok result',result)
if __name__=='__main__':request(Path(sys.argv[1]))

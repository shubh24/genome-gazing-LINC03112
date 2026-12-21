"""Fetch a fixed subset of spectra from the PRIDE public identifier service."""
import sys
import json
import urllib.parse
import subprocess
from pathlib import Path
import concurrent.futures
import time

def usi(r):
    return f"mzspec:PXD088924:{r['run']}:scan:{r['scan']}"

def decode(blob,key):
    item,=json.loads(blob)
    assert item['usi']==key and item['status']=='READABLE'
    assert len(item['mzs'])==len(item['intensities'])>0
    return item

def get(w):
    jobs=json.loads((w/'jobs.json').read_text())
    keys=[usi(row) for row in jobs]
    assert len(jobs)==len(set(keys))==54
    def one(i):
        key=keys[i];file=w/f'peaks_{i}.json'
        if file.is_file():
            decode(file.read_bytes(),key)
            return True
        url='https://www.ebi.ac.uk/pride/proxi/archive/v0.1/spectra?usi='+urllib.parse.quote(key)+'&resultType=full'
        for t in range(3):
            res=subprocess.run(['curl','-fsSL','--connect-timeout','10','--max-time','35','--max-filesize','1000000',url],capture_output=True)
            try:
                decode(res.stdout,key)
                file.write_bytes(res.stdout);print(i,'OK',flush=True)
                return True
            except (KeyError,AssertionError,TypeError,ValueError):
                print(i,'retry',t+1,res.returncode,flush=True);time.sleep(1+t)
        return False
    with concurrent.futures.ThreadPoolExecutor(5) as pool:
        print(sum(pool.map(one,range(len(keys)))),'of',len(keys),'complete')
if __name__=='__main__':
    get(Path(sys.argv[1]))

"""Query the public spectrum service with derived zero-based indices."""
import json
from pathlib import Path
from urllib.parse import quote
import subprocess
import sys
import time

priority=(5734,5733,6083,5141,5142,6082,5732,5735,5140,6084)

def usi(row):
    return f"mzspec:PXD040890:{row['key']}:index:{row['index']}"

def runner(w,limit,order=0,timeout=55):
    jobs=json.loads((w/'jobs.json').read_text())
    jobs.sort(key=lambda r:(priority.index(r['scan']),r['index']))
    if order==1:jobs.reverse()
    if order==2:jobs.sort(key=lambda r:r["index"])
    if order==3:jobs=[r for r in jobs if r["index"]==42052]
    if order==4:jobs=sorted([r for r in jobs if r["index"] in [42069,104372,104390,203946,137053]],key=lambda r:r["index"])
    for r in jobs[:limit]:
        i=r['index'];out=w/f'peaks_{i}.json'
        if out.exists():continue
        url='https://www.ebi.ac.uk/pride/proxi/archive/v0.1/spectra?usi='+quote(usi(r))+'&resultType=full'
        start=time.monotonic()
        proc=subprocess.run(['curl','-fsSL','--max-filesize','150000','--connect-timeout','12','--max-time',str(timeout),url],capture_output=True)
        print(i,proc.returncode,len(proc.stdout),round(time.monotonic()-start,2),flush=True)
        if proc.returncode==0:
            data=json.loads(proc.stdout)[0]
            if data.get('status')=='READABLE' and data.get('usi')==usi(r):
                out.write_bytes(proc.stdout)
if __name__=='__main__':runner(Path(sys.argv[1]),*map(int,sys.argv[2:]))

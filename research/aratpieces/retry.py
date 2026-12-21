"""Availability only. No assumption that a MaxQuant index identifies a raw spectrum."""
import concurrent.futures
import json
from pathlib import Path
import subprocess
import sys
from urllib.parse import quote
from survey import write

def attempt(job):
    name,n,kind,usi,precursor,z,rt=job
    url='https://www.ebi.ac.uk/pride/proxi/archive/v0.1/spectra?usi='+quote(usi)+'&resultType=full'
    raw=subprocess.run(['curl','-sSL','-m','60','--max-filesize','1500000','-w','\\n%{http_code}',url],capture_output=True)
    body,code=raw.stdout.rsplit(b'\n',1)
    status='unknown'; result='unavailable'
    try:
        r=json.loads(body)
        if isinstance(r,list) and len(r):r=r[0]
        if isinstance(r,dict):status=r.get('status','unknown')
        if status=='READABLE':
            a={item['name']:item.get('value') for item in r['attributes']}
            ok=r['usi']==usi and int(a['ms level'])==2 and int(a.get('charge state',0))==z and abs(float(a['selected ion m/z'])-precursor)<.02 and abs(float(a['scan start time'])-rt*60)<3
            result='plausible' if ok else 'mismatch'
    except (ValueError,KeyError,TypeError):pass
    row=[name,n,kind,code.decode(),status,raw.returncode,result]
    print(row,flush=True)
    return row

def run(w):
    jobs=[]
    for ar,n,index,key,id,m,z,rt in json.loads((w/'selected.json').read_text()):
        for ext in ('','.d'):
            for kind,value in [('index',index),('scan',id)]:
                jobs.append([ar,n,ext+'_'+kind,f'mzspec:PXD040890:{key}{ext}:{kind}:{value}',m,z,rt])
    r=json.loads((w/'jobs.json').read_text())[0]
    jobs.insert(0,['PXD088924',r['n'],'control',f"mzspec:PXD088924:{r['run']}:scan:{r['scan']}",(r['mass']/r['z'])+1.0072764666,r['z'],r['rt']])
    with concurrent.futures.ThreadPoolExecutor(4) as pool:
        output=list(pool.map(attempt,jobs))
    write('retry','source run kind http status exit_code result',output)
if __name__=='__main__':run(Path(sys.argv[1]))

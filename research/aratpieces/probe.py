"""Explore raw index mapping on two representative combined spectra."""
import sys
from pathlib import Path
import concurrent.futures
from urllib.parse import quote
import json
import subprocess

def raw(w,r,x):
    ar,n,scan,key,prec,m,z,rt=r
    name=f'{ar}_{n}_{x}'
    file=w/(name+'.json')
    if file.exists():return
    usi=f'mzspec:PXD040890:{key}:index:{x}'
    url='https://www.ebi.ac.uk/pride/proxi/archive/v0.1/spectra?usi='+quote(usi)+'&resultType=full'
    res=subprocess.run(['curl','-fsSL','--max-time','55','--max-filesize','2000000',url],capture_output=True)
    if res.returncode:
        print(name,res.returncode,flush=True);return
    file.write_bytes(res.stdout)
    print(name,res.stdout[:90],flush=True)
def run(w):
    with concurrent.futures.ThreadPoolExecutor(4) as pool:
        jobs=[]
        for r in json.loads((w/'selected.json').read_text()):
            for i in [r[2],r[4]-1,r[4]]:jobs.append(pool.submit(raw,w,r,i))
        for j in jobs:j.result()
if __name__=='__main__':run(Path(sys.argv[1]))

def report(w):
    from survey import write
    from hashlib import sha256
    out=[]
    for ar,n,scan,key,prec,m,z,rt in json.loads((w/'selected.json').read_text()):
        for option,x in [('combined',scan),('precursor_minus_one',prec-1),('precursor',prec)]:
            f=w/(f'{ar}_{n}_{x}'+'.json')
            row=[ar,n,option,x,m,z,rt*60]
            obs=['']*6
            if f.exists():
                j=json.loads(f.read_text())[0]
                assert j['usi']==f'mzspec:PXD040890:{key}:index:{x}'
                if j['status']=='READABLE':
                    attrs={c['name']:c.get('value') for c in j['attributes']}
                    mass=float(attrs.get('selected ion m/z','nan'));charge=int(attrs.get('charge state',0));time=float(attrs.get('scan start time','nan'))
                    ok=(abs(mass-m)<.02 and z==charge and abs(rt*60-time)<3 and int(attrs['ms level'])==2)
                    obs=[mass,charge,time,attrs['ms level'],int(ok),sha256(f.read_bytes()).hexdigest()]
            out.append(row+obs)
    write('probe','source run type index expected_mz expected_z expected_sec found_mz found_z found_sec level match sha256',out)
if __name__=='__main__':report(Path(sys.argv[1]))

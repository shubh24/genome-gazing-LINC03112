"""Download selected MaxQuant tables. Read public data without changing the archives."""
import concurrent.futures
import hashlib
import json
from pathlib import Path
import struct
import subprocess
import sys
import time
import zipfile
import zlib

PRIDE='https://ftp.pride.ebi.ac.uk/pride/data/archive/'
ROOT=Path(__file__).resolve().parent
SLICES=PRIDE+'2023/05/PXD040890/'
NEURONS=PRIDE+'2026/12/PXD088924/'
FNAME='uniprot-proteome_UP000002494_17_06_2021.fasta'
RAT='https://api.genome.ucsc.edu/getData/sequence?genome=rn7;chrom=chr20;start=54419500;end=54427000'
URLS={'rat.fasta':SLICES+FNAME,'settings':NEURONS+'mqpar.xml','samples':SLICES+'sample_list.txt','rn7.json':RAT}
for project in ('PXD040890','PXD088924'):
    URLS[project+'_0.json']='https://www.ebi.ac.uk/pride/ws/archive/v2/projects/'+project+'/files?pageSize=100&page=0'
ZS={'combined':(NEURONS,574723899),'MQ_MP':(SLICES,407801733),'MQ_NM':(SLICES,405192273)}

def fetch(url,out,off=None,n=None):
    temp=out.with_suffix(out.suffix+'.part')
    for attempt in range(28):
        if out.exists() and (n is None or out.stat().st_size==n):
            return out.read_bytes()
        pos=temp.stat().st_size if n and temp.exists() else 0
        opts=['--range',f'{off+pos}-{off+min(n,pos+600000 if attempt else n)-1}','--max-filesize',str(n-pos)] if n else []
        res=subprocess.run(['curl','-fsSL','--connect-timeout','10','-m','30',*opts,url],capture_output=True)
        if (n and res.stdout) or (not n and res.returncode==0):
            with temp.open('ab' if n else 'wb') as f:f.write(res.stdout)
            if not n or temp.stat().st_size==n:
                temp.replace(out)
                print('Fetched',out.name,out.stat().st_size,flush=True)
                return out.read_bytes()
        print('Retry',out.name,attempt,res.returncode,flush=True)
        time.sleep(min(2,attempt+1))
    raise RuntimeError(out)

def extract(w,archive):
    base,size=ZS[archive]
    url=base+archive+'.zip'
    tail=w/(archive+'.end')
    fetch(url,tail,size-65536,65536)
    with zipfile.ZipFile(tail) as z:
        names=['parameters','summary','peptides']
        if archive=='combined':names.insert(0,'msmsScans')
        else:names.insert(0,'accumulatedMsmsScans')
        for name in names:
            info=z.getinfo(archive+'/txt/'+name+'.txt')
            target=w/(archive+'_'+name+'.txt')
            start=info.header_offset+size-65536
            if not target.exists():
                b=fetch(url,target.with_suffix('.head'),start,8192 if name=='accumulatedMsmsScans' else 256)
                assert b[:4]==b'PK\x03\x04' and info.compress_type==8
                start+=30+sum(struct.unpack('<HH',b[26:30]))
                blocks=[]
                with concurrent.futures.ThreadPoolExecutor(3) as pool:
                    pending=[pool.submit(fetch,url,target.with_suffix(f'.{j}'),start+j,min(3500000,info.compress_size-j)) for j in range(0,info.compress_size,3500000)]
                    blocks=[job.result() for job in pending]
                raw=zlib.decompress(b''.join(blocks),-15)
                assert len(raw)==info.file_size and zlib.crc32(raw)==info.CRC
                target.write_bytes(raw)
            assert zlib.crc32(target.read_bytes())==info.CRC and target.stat().st_size==info.file_size
            print('Verified',target.name,info.file_size,flush=True)

def setup(w):
    for k in ('rn7.json','PXD040890_0.json','PXD088924_0.json','settings','samples','rat.fasta'):
        fetch(URLS[k],w/k)
    for code,names in [('PXD040890',{'rat.fasta':FNAME,'samples':'sample_list.txt'}),('PXD088924',{'settings':'mqpar.xml'})]:
        d={r['fileName']:r for r in json.load(open(w/(code+'_0.json')))}
        for k,n in names.items():
            assert (w/k).stat().st_size==d[n]['fileSizeBytes']
            if d[n]['checksum']:
                assert hashlib.sha1((w/k).read_bytes()).hexdigest()==d[n]['checksum']
    print('Verified files',flush=True)

if __name__=='__main__':
    work=Path(sys.argv[1])
    work.mkdir(parents=True,exist_ok=True)
    with concurrent.futures.ThreadPoolExecutor(4) as pool:
        jobs=[pool.submit(setup,work)]+[pool.submit(extract,work,name) for name in ZS]
        for j in jobs:j.result()

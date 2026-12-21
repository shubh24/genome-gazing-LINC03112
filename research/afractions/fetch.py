"""Read only the scan records from the MaxQuant archive."""
import concurrent.futures
import hashlib
import csv
import subprocess
import sys
import struct
import zlib
from pathlib import Path
from zipfile import ZipFile

BASE = "https://ftp.pride.ebi.ac.uk/pride/data/archive/2022/05/PXD027456/"
API = "https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD027456/files?pageSize=100"
N = 6139605239

def get(url,out,start=None,end=None):
    extra=[]
    if start is not None:
        extra=['--range',f'{start}-{end-1}','--max-filesize',str(end-start)]
    if not out.exists() or (start is not None and out.stat().st_size!=end-start):
        subprocess.run(['curl','-fsSL','--retry-all-errors','--retry','5','--max-time','300',*extra,url,'-o',out],check=True)
    if start is not None:
        assert out.stat().st_size==end-start

def run(p):
    p.mkdir(parents=True,exist_ok=True)
    for src in csv.DictReader(open(Path(__file__).resolve().parents[1]/'amembrane/sources.csv')):
        if src['input'] in ('ref.gz','mq.xml'):
            path=p/src['input']
            get(src['source'],path)
            assert hashlib.sha256(path.read_bytes()).hexdigest()==src['sha256']
    get(API,p/'files.json')
    get(BASE+'txt.zip',p/'end',N-65536,N)
    with ZipFile(p/'end') as z:
        info=z.getinfo('txt/msmsScans.txt')
        start=info.header_offset+N-65536
        assert start==5742490795 and info.compress_size==343590950
    get(BASE+'txt.zip',p/'ms.head',start,start+262144)
    h=(p/'ms.head').read_bytes()
    assert h[:4]==b'PK\x03\x04'
    skip=30+sum(struct.unpack('<HH',h[26:30]))
    assert skip==47
    first=start+skip
    size=info.compress_size
    queue=[]
    for off in range(0,size,40000000):
        queue.append((first+off,first+min(size,off+40000000),p/f'block_{off}'))
    def fetch(item):
        begin,end,out=item
        get(BASE+'txt.zip',out,begin,end)
        print('Verified size',out.name,out.stat().st_size,flush=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=5) as pool:
        list(pool.map(fetch,queue))
    crc=total=0
    inflater=zlib.decompressobj(-15)
    digest=hashlib.sha256()
    for _,_,chunk in queue:
        with chunk.open('rb') as f:
            while b:=f.read(1024*1024):
                part=inflater.decompress(b)
                digest.update(part)
                total+=len(part)
                crc=zlib.crc32(part,crc)
    assert crc==info.CRC and total==info.file_size and inflater.eof
    print('Scan table',digest.hexdigest(),total,crc)
if __name__=='__main__':
    run(Path(sys.argv[1]))

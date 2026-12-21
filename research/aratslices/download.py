"""Select two study tables and the instrument index. No full raw instrument files."""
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

ROOT=Path(__file__).resolve().parent
API='https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD040890/files?pageSize=100&page=0'
def fetch(url,path,offset,size):
    if path.exists() and path.stat().st_size==size:return path.read_bytes()
    for t in range(40):
        pos=path.stat().st_size if path.exists() else 0
        if pos==size:return path.read_bytes()
        n=min(size-pos,3200000 if t==0 else 1200000)
        h=path.with_suffix(path.suffix+'.head')
        r=subprocess.run(['curl','-fsSL','--max-time','30','--connect-timeout','10','--max-filesize',str(n),'-D',h,'--range',f'{offset+pos}-{offset+pos+n-1}',url],capture_output=True)
        if r.stdout:
            head=h.read_text().lower()
            assert f'content-range: bytes {offset+pos}-{offset+pos+n-1}/' in head
            assert len(r.stdout)<=n
            with path.open('ab') as stream:stream.write(r.stdout)
        if path.exists() and path.stat().st_size==size:return path.read_bytes()
        time.sleep(.4)
    raise RuntimeError(path.name)
def pick(w,group):
    if not (w/'files.json').exists():
        subprocess.run(['curl','-fsSL','--max-time','30',API,'-o',w/'files.json'],check=True)
    inventory=json.loads((w/'files.json').read_bytes())
    entry=next(row for row in inventory if ('_NM07_' in row['fileName'] if group=='tdf' else row['fileName']==group+'.zip'))
    return int(entry['fileSizeBytes']),next(a['value'] for a in entry['publicFileLocations'] if a['name']=='FTP Protocol').replace('ftp:','https:')
def extract(w,group):
    size,url=pick(w,group)
    tail=w/('tail' if group=='tdf' else group+'_tail')
    fetch(url,tail,size-65536,65536)
    with zipfile.ZipFile(tail) as arc:
        name='analysis.tdf' if group=='tdf' else 'accumulatedMsmsScans.txt'
        info=next(x for x in arc.infolist() if x.filename.endswith('/'+name))
        start=size-65536+info.header_offset
        b=fetch(url,w/(group+'_head'),start,256)
        assert b[:4]==b'PK\x03\x04' and info.compress_type==8
        offset=30+sum(struct.unpack('<HH',b[26:30]))
        parts=[]
        for i in range(0,info.compress_size,3200000):
            parts.append(fetch(url,w/f'{group}_{i}',start+offset+i,min(info.compress_size-i,3200000)))
            print(group,i,'done',flush=True)
        data=zlib.decompress(b''.join(parts),-15)
        assert len(data)==info.file_size and zlib.crc32(data)==info.CRC
        (w/group).write_bytes(data)
        print('verified',group,len(data),hashlib.sha256(data).hexdigest(),flush=True)
def run(w):
    w.mkdir(exist_ok=True,parents=True)
    if not (w/'files.json').exists():pick(w,'tdf')
    with concurrent.futures.ThreadPoolExecutor(2) as pool:
        jobs=[pool.submit(extract,w,k) for k in ('tdf','MQ_NM','MQ_MP')]
        for j in jobs:j.result()
if __name__=='__main__':run(Path(sys.argv[1]))

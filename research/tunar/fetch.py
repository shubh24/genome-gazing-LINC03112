"""Retrieve only the specified byte ranges. Cache everything outside the repository."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import csv,hashlib,zlib,struct,sys,subprocess as sp
D=Path(__file__).resolve().parent
def digest(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def fetch(r):
    p=work/r['file']
    if p.exists() and digest(p)==r['sha256']:return
    args=['curl','-fsSL','--retry','8','--retry-all-errors','--retry-delay','3','--connect-timeout','15']
    if r['start']:args+=['-r',f"{r['start']}-{int(r['end_exclusive'])-1}"]
    sp.run(args+[r['url'],'-o',str(p)],check=True)
    assert digest(p)==r['sha256'],p
def unpack(parts,path,checksum):
    z=zlib.decompressobj(-15)
    crc=0
    with path.open('wb') as o:
        for j,part in enumerate(parts):
            b=part.read_bytes()
            if j==0:
                assert b[:4]==b'PK\x03\x04'
                start=30+sum(struct.unpack_from('<HH',b,26))
                b=b[start:]
            out=z.decompress(b)
            crc=zlib.crc32(out,crc)
            o.write(out)
        assert z.eof and crc==int(checksum)
if __name__=='__main__':
    work=Path(sys.argv[1])
    work.mkdir(parents=True,exist_ok=True)
    rows=list(csv.DictReader((D/'files.csv').open()))
    with ThreadPoolExecutor(3) as pool:list(pool.map(fetch,rows))
    for k in sorted(set(r['output'] for r in rows if r['output'])):
        group=sorted([r for r in rows if r['output']==k],key=lambda r:int(r['start']))
        unpack([work/r['file'] for r in group],work/k,group[0]['crc32'])

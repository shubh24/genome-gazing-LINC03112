"""E124. Small public archive and metadata, no raw files."""
import hashlib
import json
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

API='https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD016552'
NAMES=['MaxQuant_Output.zip','mqpar.xml','PXD016552_community_annotated.sdrf.tsv']
def get(url,path,off=None,size=None):
    if path.exists() and (not size or path.stat().st_size==size):return
    cmd=['curl','-fsSL','--retry','5','--retry-all-errors','--connect-timeout','10','--max-time','45','--max-filesize',str(size or 2000000)]
    if off is not None:cmd+=['--range',f'{off}-{off+size-1}']
    temp=path.with_name(path.name+'.part')
    subprocess.run([*cmd,url,'-o',str(temp)],check=True)
    if size:assert temp.stat().st_size==size
    temp.replace(path)

def main(p):
    p.mkdir(exist_ok=True)
    get(API,p/'metadata.json')
    get(API+'/files',p/'files.json')
    files=json.loads((p/'files.json').read_bytes())
    for name in NAMES[1:]+NAMES[:1]:
        if name==NAMES[0] and '--member' in sys.argv:
            from evidence import fill,unpack
            fill(p)
            unpack(p)
            return
        row,=[r for r in files if r['fileName']==name]
        url=next(x['value'] for x in row['publicFileLocations'] if x['value'].startswith('ftp://')).replace('ftp://','https://')
        n=row['fileSizeBytes']
        if n<1000000:get(url,p/name,size=n)
        elif not (p/name).exists():
            chunk=4000000
            def part(off):
                path=p/f'block_{off}'
                get(url,path,off,min(n-off,chunk))
                print(off,flush=True)
                return path
            with ThreadPoolExecutor(max_workers=3) as pool:
                inputs=list(pool.map(part,range(0,n,chunk)))
            with (p/name).open('wb') as out:
                for x in inputs:out.write(x.read_bytes())
        assert (p/name).stat().st_size==n
        if row.get('checksum'):
            with (p/name).open('rb') as f:assert hashlib.file_digest(f,'sha1').hexdigest()==row['checksum']
        print('Verified',name,n,flush=True)
if __name__=='__main__':main(Path(sys.argv[1]))

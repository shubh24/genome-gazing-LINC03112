"""Retrieve the three ENA libraries with range requests. Based on E122."""
import csv,hashlib,http.client,sys,time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

def md5(f):
    with open(f,'rb') as h:
        return hashlib.file_digest(h,'md5').hexdigest()

def fetch(folder,row,workers):
    run=row['run_accession']
    TOTAL=int(row['fastq_bytes'])
    HOST,tail=row['fastq_ftp'].split('/',1)
    assert HOST=='ftp.sra.ebi.ac.uk'
    NAME='/'+tail
    output=folder/(run+'.fastq.gz')
    if output.exists() and md5(output)==row['fastq_md5']:return
    blocks=list(range(0,TOTAL,8000000))
    def process(part):
        c=None
        for start in part:
            file=folder/f'{run}_{start}'
            n=min(TOTAL-start,8000000)
            for i in range(30):
                size=file.stat().st_size if file.exists() else 0
                if size==n:break
                assert size<n
                left=start+size
                right=start+n-1
                try:
                    if c is None: c=http.client.HTTPSConnection(HOST,timeout=18)
                    c.request('GET',NAME,headers={'Range':f'bytes={left}-{right}'})
                    response=c.getresponse()
                    assert response.status==206 and response.getheader('content-range')==f'bytes {left}-{right}/{TOTAL}'
                    with file.open('ab') as h:
                        while line:=response.read(32768):
                            assert h.tell()+len(line)<=n
                            h.write(line)
                    assert file.stat().st_size==n
                    print('done',start,flush=True)
                    break
                except (OSError,AssertionError,http.client.HTTPException) as exc:
                    if c:c.close()
                    c=None
                    print('retry',start,size,type(exc).__name__,flush=True)
                    time.sleep(min(5,i+1))
            assert file.stat().st_size==n
        if c:c.close()
    with ThreadPoolExecutor(workers) as pool:
        list(pool.map(process,[blocks[j::workers] for j in range(workers)]))
    with output.open('wb') as h:
        for start in blocks: h.write((folder/f'{run}_{start}').read_bytes())
    assert output.stat().st_size==TOTAL and md5(output)==row['fastq_md5']
    print('OK',md5(output))

    for start in blocks:(folder/f'{run}_{start}').unlink()

if __name__=='__main__':
    with Path(__file__).with_name('runs.tsv').open() as src:
        for row in sorted(csv.DictReader(src,delimiter='\t'),key=lambda r:int(r['fastq_bytes'])):
            fetch(Path(sys.argv[1]),row,int(sys.argv[2]))

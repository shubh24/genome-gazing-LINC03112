"""Resume SRR9596299 from the E008 prefix or an empty directory."""
from pathlib import Path
import hashlib, http.client, time, sys
from concurrent.futures import ThreadPoolExecutor

HOST='ftp.sra.ebi.ac.uk'
NAME='/vol1/fastq/SRR959/009/SRR9596299/SRR9596299.fastq.gz'
PREFIX=394909060
TOTAL=627786997

def md5(f):
    with open(f,'rb') as h:
        return hashlib.file_digest(h,'md5').hexdigest()

def fetch(folder, old):
    folder.mkdir(exist_ok=True,parents=True)
    output=folder/'SRR9596299.fastq.gz'
    if old is not None:
        assert old.stat().st_size==PREFIX and md5(old)=='a4a2165a223568264ba0fb9264f0b277'
    if output.is_file() and md5(output)=='c5ee6b8bdcbb234068c1e04683830b1c':
        return
    blocks=list(range(PREFIX if old else 0,TOTAL,8000000))
    def process(part):
        c=None
        for start in part:
            file=folder/f'segment_{start}'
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
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(process,[blocks[j::4] for j in range(4)]))
    with output.open('wb') as h:
        if old:
            with old.open('rb') as f:
                while s:=f.read(1024*1024):h.write(s)
        for start in blocks: h.write((folder/f'segment_{start}').read_bytes())
    assert output.stat().st_size==TOTAL and md5(output)=='c5ee6b8bdcbb234068c1e04683830b1c'
    print('OK',md5(output))

if __name__=='__main__':fetch(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else None)

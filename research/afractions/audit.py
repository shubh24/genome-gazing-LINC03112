"""Check F3 transfer boundaries, selected long intervals and complete file digests."""
from concurrent.futures import ThreadPoolExecutor
import hashlib
from pathlib import Path
import sys
from fetch import get
from pair import choose
from scan import write


def audit(p):
    two=choose(p)
    urls=[next(x["value"] for x in r["publicFileLocations"] if x["name"]=="FTP Protocol").replace("ftp://","https://") for r in two]
    n=two[0]["fileSizeBytes"]
    small=[(x-4096,x+4096)for x in range(1048576,n,64000000)]
    small+=[(0,4096),(n-4096,n)]
    jobs=[("boundary",a,b,p/f"test_{a}_{b}") for a,b in small]
    for x in range(1217048576,1281048576,8000000):
        jobs.append(("block",x,x+8000000,p/f"verify3_{x}"))
    for x in range(2241048576,2305048576,8000000):
        jobs.append(("block",x,x+8000000,p/f"retry_3_{x}"))
    def compare(job):
        kind,a,b,path=job
        get(urls[0],path,a,b)
        with (p/"F3.raw").open("rb")as stream:
            stream.seek(a)
            payload=stream.read(b-a)
        return kind,a,b,int(payload==path.read_bytes()),hashlib.sha256(payload).hexdigest()
    with ThreadPoolExecutor(max_workers=3)as pool:
        tests=list(pool.map(compare,jobs))
    write("probes","test first_byte end_exclusive equal sha256",tests)
    rows=[]
    chunks=[]
    for f,meta in zip("37",two):
        path=p/f"F{f}.raw"
        n=meta["fileSizeBytes"]
        assert path.stat().st_size==n
        sha1=hashlib.sha1()
        sha256=hashlib.sha256()
        with path.open("rb")as stream:
            for x in [0,*range(1048576,n,64000000)]:
                assert stream.tell()==x
                payload=stream.read(1048576 if x==0 else 64000000)
                sha1.update(payload)
                sha256.update(payload)
                chunks.append([f,x,len(payload),hashlib.sha256(payload).hexdigest()])
        expected=meta["checksum"]
        rows.append([f,n,expected,sha1.hexdigest(),sha256.hexdigest(),int(sha1.hexdigest()==expected)])
    write("chunks","fraction first_byte size sha256",chunks)
    write("integrity","fraction bytes expected_sha1 actual_sha1 sha256 verified",rows)


if __name__=="__main__":
    audit(Path(sys.argv[1]))

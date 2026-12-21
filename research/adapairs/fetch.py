"""Obtain and verify public E126 data in a separate reference directory."""
import hashlib
import subprocess
import sys
from pathlib import Path
from model import BASE, read


def run(work):
    work.mkdir(exist_ok=True,parents=True)
    for inp,name in zip(read("sources"),["SRR9596299.fastq.gz","cds.fna.gz"],strict=True):
        path=work/name
        if not path.exists():
            if name.startswith("SRR"):
                subprocess.run([sys.executable,BASE.parent/"arattarget/archive.py",work],check=True)
            else:
                subprocess.run(["curl","-fsSL","--max-time","180","--retry","2",inp["url"],"-o",path],check=True)
        assert path.stat().st_size==int(inp["bytes"])
        for alg in ("md5","sha256"):
            with path.open("rb") as f:assert hashlib.file_digest(f,alg).hexdigest()==inp[alg]
        print("Verified",name)


if __name__=="__main__":
    run(Path(sys.argv[1]).resolve())

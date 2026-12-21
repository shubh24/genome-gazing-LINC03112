"""Fetch only the small GEO and recount3 summaries. Verify the original SHA-256 digests."""
from pathlib import Path
import hashlib,subprocess,sys,csv
work=Path(sys.argv[1])
work.mkdir(parents=True,exist_ok=True)
with open('sources.csv') as f:
    for r in csv.DictReader(f):
        p=work/r['file']
        if not p.is_file():
            subprocess.run(['curl','-fsSL','--retry','2','--max-time','90',r['url'],'-o',str(p)],check=True)
        assert hashlib.sha256(p.read_bytes()).hexdigest()==r['sha256'],p.name

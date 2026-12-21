"""Retrieve public source tables and confirm fixed snapshot digests."""
import csv
import hashlib
from pathlib import Path
import subprocess
import sys

folder=Path(sys.argv[1])
folder.mkdir(parents=True,exist_ok=True)
index="https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD035950/files?pageSize=200"

def fetch(url,dest):
    subprocess.run(["curl","-fsSL","--retry","3","--max-time","300","-C","-",url,"-o",str(dest)],check=True)

if not (folder/"list.json").exists():
    fetch(index,folder/"list.json")
with open("sources.csv") as f:
    for row in csv.DictReader(f):
        dest=folder/row["file"]
        if not dest.exists() or dest.stat().st_size<int(row["bytes"]):
            fetch(row["url"],dest)
        assert hashlib.sha256(dest.read_bytes()).hexdigest()==row["sha256"],dest

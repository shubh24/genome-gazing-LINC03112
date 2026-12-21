"""Restore the public sarcolipin model inputs in a fresh work directory."""
from pathlib import Path
import csv
import hashlib
import subprocess

with Path(__file__).with_name('sources.csv').open() as manifest:
    for row in csv.DictReader(manifest):
        output=Path(row['file'])
        assert output.name==row['file']
        local=output if output.exists() else output.with_suffix(output.suffix+'.part')
        if local!=output:
            subprocess.run(['curl','-fsSL','--retry','3',row['url'],'-o',str(local)],check=True)
        if hashlib.sha256(local.read_bytes()).hexdigest()!=row['sha256']:
            raise ValueError(f'Source differs from the saved input {local}')
        if local!=output:
            local.replace(output)
        print(output,'OK')

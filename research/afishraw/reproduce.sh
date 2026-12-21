#!/bin/sh
# Run from research/afishraw with a new temporary working directory.
set -eu
w=$1
python3 fetch.py "$w"
python3 reference.py "$w"
python3 extract.py "$w"
python3 score.py "$w"
python3 followup.py "$w"
python3 pairref.py "$w"
python3 - "$w" <<'PY'
import subprocess, sys
from pathlib import Path
w=Path(sys.argv[1])
with subprocess.Popen(['vdb-dump',str(w/'SRR836199'),'-C','READ','-f','tab'],stdout=subprocess.PIPE) as inp:
    with (w/'pairhits').open('wb') as out:
        result=subprocess.run([str(w/'filter'),str(w/'pairrefs'),'pair_scan.csv'],stdin=inp.stdout,stdout=out)
    inp.stdout.close()
    assert inp.wait()==0 and result.returncode==0
PY
python3 uniqueness.py "$w"
python3 paired.py "$w"
python3 check.py

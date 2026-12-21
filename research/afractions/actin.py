"""Compare one A modification with the most common published competitor."""
import csv
import gzip
from pathlib import Path
import sys

from scan import A, AC, OX, RES, W, write


def run(p):
    assigned = list(csv.DictReader(open("alternatives.csv")))
    sequence = "EITALAPSTMK"
    assert sum(int(r["scans"]) for r in assigned if r["assigned_sequence"] == sequence)==183
    ref = gzip.open(p/"ref.gz","rt").read().lstrip(">").split("\n>")
    matches = sorted((h.split("|")[1], h.split("GN=")[1].split()[0]) for h in ref if sequence in "".join(h.splitlines()[1:]))
    assert len(matches)==6
    a = W + sum(RES[x] for x in A[:10])+AC+OX
    b = W + sum(RES[x] for x in sequence)
    assert abs(a-b) < 1e-6
    write("actin","sequence neutral_Da accessions genes",
          [[A[:10],round(a,9),"-","-"],
           [sequence,round(b,9)," ".join(m[0] for m in matches)," ".join(m[1] for m in matches)]])


if __name__=="__main__":
    run(Path(sys.argv[1]))

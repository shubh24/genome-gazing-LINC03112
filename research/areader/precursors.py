"""Check the effect of a possible gel adduct on precursor availability."""

import re
import csv
import sys
from collections import Counter
from pathlib import Path
from prepare import HERE
from summarize import put


def masses(path):
    pat = re.compile(rb'accession="MS:(1000744|1000041)" value="([^"]+)"')
    with path.open("rb") as f:
        for line in f:
            if b"<spectrum " in line:
                m = z = None
            if b"<cvParam " in line:
                found = pat.search(line)
                if found:
                    if found[1] == b"1000744":
                        m = float(found[2])
                    else:
                        z = int(found[2])
            if b"</spectrum>" in line:
                assert m and z
                yield (m - 1.0072764666) * z


def main(work):
    inputs = list(csv.DictReader((HERE / "../aneurons/targets.csv").open()))
    targets = [r for r in inputs if r["target"].startswith("A_")]
    files = sorted(work.glob("NGN2_*.mzML"))
    assert len(files) == 6
    rows = []
    for f in files:
        data = list(masses(f))
        for chem, mod in [("protected", 57.021464), ("gel", 71.037114)]:
            cnt = Counter()
            for t in targets:
                mass = float(t["neutral_mass"]) + t["sequence"].count("C") * (
                    mod - 57.021464
                )
                for k in range(3):
                    goal = mass + 1.003354835 * k
                    cnt[t["target"]] += sum(abs(m - goal) <= mass * 20e-6 for m in data)
            rows.append([f.stem, chem, len(data), *cnt.values()])
    put("precursors.csv", rows, "run setting spectra " + " ".join(cnt))


if __name__ == "__main__":
    main(Path(sys.argv[1]))

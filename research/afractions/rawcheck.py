"""Read the same pilot spectra directly from the checksummed RAW files."""
from collections import defaultdict
from pathlib import Path
import hashlib
import json
import subprocess
import sys

from pair import choose
from proxi import select
from scan import write
from score import inspect


def run(p, dotnet, parser, selected='37'):
    jobs = defaultdict(list)
    for priority, key, scan, *_ in select(p):
        if priority in (1,2):
            jobs[key[-1]].append(scan)
    records = {}
    provenance = []
    for fraction, meta in zip("37", choose(p)):
        if fraction not in selected:
            continue
        raw = (p / f"F{fraction}.raw").resolve()
        assert raw.stat().st_size == meta["fileSizeBytes"]
        with raw.open("rb") as stream:
            assert hashlib.file_digest(stream,"sha1").hexdigest() == meta["checksum"]
        with raw.open("rb") as stream:
            sha256 = hashlib.file_digest(stream,"sha256").hexdigest()
        scans = sorted(set(jobs[fraction]))
        ids = ",".join(map(str, scans))
        cmd = [dotnet,parser,"query",f"-i={raw}",f"-n={ids}","-s"]
        raw_data = json.loads(subprocess.check_output(cmd))
        observed = []
        for entry in raw_data:
            attrs = {r["name"]:r.get("value") for r in entry["attributes"]}
            scan = int(attrs["scan number"])
            assert attrs["ms level"] == "2"
            assert len(entry["mzs"]) == len(entry["intensities"]) > 0
            records[fraction,scan] = (float(attrs["selected ion m/z"]),int(attrs.get("charge state") or 0),
                                      list(zip(entry["mzs"],entry["intensities"])))
            observed.append(scan)
        assert sorted(observed) == scans
        provenance.append([fraction,raw.stat().st_size,meta["checksum"],sha256,len(scans)])
    write("pair_files","fraction bytes pride_sha1 sha256 scans",provenance)
    inspect(p,"pair",records)


if __name__ == "__main__":
    run(Path(sys.argv[1]),*sys.argv[2:])

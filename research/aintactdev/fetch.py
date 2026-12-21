"""Retrieve aggregate public peak and assignment files for PXD008795."""

import concurrent.futures
import gzip
import hashlib
import json
import subprocess
import sys
from pathlib import Path
from urllib.parse import quote

BASE = "https://ftp.pride.ebi.ac.uk/pride/data/archive/2018/08/PXD008795/"
LIST = "https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD008795/files?pageSize=200"


def get(url, file):
    if file.is_file():
        return
    tmp = file.with_suffix(file.suffix + ".partial")
    subprocess.run(
        [
            "curl",
            "-fsSL",
            "--max-time",
            "180",
            "--retry",
            "5",
            "--retry-all-errors",
            "--retry-delay",
            "1",
            "--max-filesize",
            "100000000",
            url,
            "-o",
            tmp,
        ],
        check=True,
    )
    tmp.replace(file)


def scan(d):
    rows = json.loads((d / "pfiles.json").read_bytes())
    files = [
        r for r in rows if r["fileName"].endswith((".mgf", ".mzid.gz", ".sdrf.tsv"))
    ]
    assert len(files) == 22
    return sorted(files, key=lambda r: (int(r["fileSizeBytes"]), r["fileName"]))


def fetch(d, adult=False):
    assert not d.resolve().is_relative_to(Path(__file__).resolve().parents[2])
    d.mkdir(exist_ok=True, parents=True)
    get(LIST, d / "pfiles.json")

    def each(row):
        name = row["fileName"]
        assert Path(name).name == name
        file = d / name
        get(BASE + quote(name), file)
        raw = file.read_bytes()
        size = len(gzip.decompress(raw)) if name.endswith(".gz") else len(raw)
        assert size == int(row["fileSizeBytes"]), (name, size, row["fileSizeBytes"])
        if row["checksum"]:
            assert hashlib.sha1(raw).hexdigest() == row["checksum"]
        print(name, size, flush=True)

    items = [r for r in scan(d) if not r["fileName"].endswith(".sdrf.tsv")]
    items = [
        r
        for r in items
        if r["fileName"].startswith(("160708", "171123", "CORTEXneurons", "POMCNEURON"))
        or (adult and r["fileName"].endswith(".mzid.gz"))
    ]
    assert len(items) == (13 if adult else 8)
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(each, items))


if __name__ == "__main__":
    fetch(Path(sys.argv[1]), "--include-adult-tables" in sys.argv)

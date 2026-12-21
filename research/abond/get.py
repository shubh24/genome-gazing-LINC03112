"""Reacquire the two HUES9 peak lists and both culture assignment files."""

import csv
import hashlib
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASE = "https://ftp.pride.ebi.ac.uk/pride/data/archive/2018/08/PXD008795/"
INPUT = HERE.parent / "aintactdev/inputs.csv"


def wanted():
    with INPUT.open() as f:
        return [
            r
            for r in csv.DictReader(f)
            if r["group"] == "HUES9_hypothalamic"
            or r["file"] == "CORTEXneuronsACN.mzid.gz"
        ]


def download(out, url, sha):
    if not out.is_file():
        tmp = out.with_suffix(out.suffix + ".part")
        for _ in range(5):
            call = subprocess.run(
                [
                    "curl",
                    "-fsSL",
                    "-C",
                    "-",
                    "--max-time",
                    "130",
                    "--max-filesize",
                    "50000000",
                    url,
                    "-o",
                    tmp,
                ],
                check=False,
            )
            if call.returncode == 0:
                tmp.replace(out)
                break
    assert hashlib.sha256(out.read_bytes()).hexdigest() == sha, out.name
    print(out.name, out.stat().st_size, flush=True)


def inputs(root):
    assert not root.resolve().is_relative_to(HERE.parents[1])
    root.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(max_workers=3) as pool:
        work = [
            pool.submit(download, root / r["file"], BASE + r["file"], r["sha256"])
            for r in wanted()
        ]
        for job in work:
            job.result()


if __name__ == "__main__":
    inputs(Path(sys.argv[1]))

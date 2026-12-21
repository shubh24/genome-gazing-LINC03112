"""Fetch PXD035950 neuronal or brain material, keep local copies outside the repository."""

import hashlib
import json
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

BASE = "https://ftp.pride.ebi.ac.uk/pride/data/archive/2022/09/PXD035950/"
INDEX = (
    "https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD035950/files?pageSize=200"
)


def verified(file, record):
    if not file.exists() or file.stat().st_size != record["fileSizeBytes"]:
        return False
    with file.open("rb") as f:
        return hashlib.file_digest(f, "sha1").hexdigest() == record["checksum"]


def acquire(root, group):
    root.mkdir(parents=True, exist_ok=True)
    index = root / "list.json"
    if not index.exists():
        subprocess.run(
            ["curl", "-fLsS", "--max-time", "40", "--retry", "3", INDEX, "-o", index],
            check=True,
        )
    details = {r["fileName"]: r for r in json.loads(index.read_text())}

    def get(item):
        path = root / item
        for k in range(9):
            if verified(path, details[item]):
                print(item, "verified", flush=True)
                return
            if k:
                time.sleep(min(10, k * 2))
            subprocess.run(
                [
                    "curl",
                    "-fsSL",
                    "--connect-timeout",
                    "18",
                    "--max-time",
                    "135",
                    "-C",
                    "-",
                    BASE + item,
                    "-o",
                    path,
                ],
                check=False,
            )
            print(item, path.stat().st_size if path.is_file() else 0, flush=True)
        assert verified(path, details[item]), item

    items = sorted(
        name
        for name in details
        if name.startswith(group + "_") and name.endswith(".raw")
    )
    assert len(items) == {"NGN2": 6, "prenatal_cortex": 3, "adult_cortex": 5}[group]
    items += [group + "_mqpar.xml", group + "_reference_ORFs.fa"]
    with ThreadPoolExecutor(max_workers=5) as pool:
        list(pool.map(get, items))


if __name__ == "__main__":
    acquire(Path(sys.argv[1]), sys.argv[2] if len(sys.argv) > 2 else "NGN2")

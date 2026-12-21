"""Retrieve public supplements or check the optional MassIVE file listing."""

import hashlib
import json
import re
import subprocess
import sys
from collections import Counter
from pathlib import Path

from review import HERE, SOURCES, write

LIST = (
    "https://massive.ucsd.edu/ProteoSAFe/dataset_files.jsp?"
    "task=0cc67dac2ed74fd0b6ef69d6ae54d8aa"
)
PMC = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12173667.1/"


def get(url, path):
    if path.is_file():
        return
    tmp = path.with_suffix(path.suffix + ".tmp")
    subprocess.run(
        [
            "curl",
            "-fsSL",
            "--max-time",
            "90",
            "--max-filesize",
            "12000000",
            url,
            "-o",
            tmp,
        ],
        check=True,
    )
    tmp.replace(path)


def manifest(d):
    p = d / "dataset.html"
    get(LIST, p)
    data = json.loads(
        re.search(r"var dataset_files = (.+?);[\r\n]", p.read_text()).group(1)
    )
    assert len(data["row_data"]) == data["total_rows"] == 825
    counts = Counter()
    sizes = Counter()
    for row in data["row_data"]:
        ext = Path(row["file_descriptor"]).suffix
        k = (row["relative_path"], ext)
        counts[k] += 1
        sizes[k] += int(row["size"])
    write(
        "inventory",
        "category extension files bytes",
        (
            [folder, ext, n, sizes[folder, ext]]
            for (folder, ext), n in sorted(counts.items())
        ),
    )


if __name__ == "__main__":
    directory = Path(sys.argv[1]).resolve()
    assert not directory.is_relative_to(HERE.parents[1]), "Use a folder outside Git"
    directory.mkdir(parents=True, exist_ok=True)
    if len(sys.argv) > 2:
        assert sys.argv[2] == "--inventory"
        manifest(directory)
    else:
        for file, expected in SOURCES.values():
            p = directory / file
            get(PMC + file, p)
            assert hashlib.sha256(p.read_bytes()).hexdigest() == expected, file

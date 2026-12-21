"""Prepare the augmented FASTA reference."""

import csv
import hashlib
import gzip
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def inputs():
    t = dict(
        r.split() for r in (HERE / "../aidentity/targets.txt").read_text().splitlines()
    )
    with (HERE / "../evolution/frames.csv").open() as f:
        b = next(r for r in csv.DictReader(f) if r["assembly"] == "hg38")[
            "predicted_if_ATG_and_stop"
        ]
    assert [len(t["A_full"]), len(b), len(t["extended_full"])] == [42, 73, 60]
    return {"LINC_A": t["A_full"], "LINC_B": b, "LINC_long": t["extended_full"]}


def prepare(work):
    ref = work / "ref.gz"
    with (HERE / "../amembrane/sources.csv").open() as f:
        info = next(r for r in csv.DictReader(f) if r["input"] == "ref.gz")
    assert hashlib.sha256(ref.read_bytes()).hexdigest() == info["sha256"]
    records = gzip.decompress(ref.read_bytes()).decode().strip()
    assert sum(r.startswith(">") for r in records.splitlines()) == 20414
    with (work / "proteins.fa").open("w") as out:
        print(records, file=out)
        for tag, aa in inputs().items():
            print(f">{tag}\n{aa}", file=out)
    settings = json.loads((HERE / "search.json").read_text())
    free = {**settings, "database": {**settings["database"], "static_mods": {}}}
    (work / "free.json").write_text(json.dumps(free, indent=2) + "\n")
    gel = {
        **settings,
        "database": {**settings["database"], "static_mods": {"C": 71.037114}},
    }
    (work / "gel.json").write_text(json.dumps(gel, indent=2) + "\n")
    settings["fragment_tol"] = {"ppm": [-20, 20]}
    settings["deisotope"] = True
    (work / "high.json").write_text(json.dumps(settings, indent=2) + "\n")


if __name__ == "__main__":
    prepare(Path(sys.argv[1]))

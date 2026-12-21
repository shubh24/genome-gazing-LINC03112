"""Retrieve a defined subset of the public spectra. Keep file names in scratch only."""

import concurrent.futures
import json
import subprocess
import sys
import time
from pathlib import Path
from urllib.parse import quote

BASE = "https://www.ebi.ac.uk/pride/proxi/archive/v0.1/spectra?usi="


def selected(p, wide=False):
    if wide:
        return [
            r
            for r in json.loads((p / "hits.json").read_text())
            if r["g"].startswith("A_")
            and r["g"] != "A_start"
            and 5 < abs(r["ppm"]) <= 20
        ]
    rows = [r for r in json.loads((p / "hits.json").read_text()) if abs(r["ppm"]) <= 5]
    unc = [r for r in rows if r["g"].startswith("A_") and r["status"] == "unassigned"]
    anchors = {}
    for r in sorted(rows, key=lambda r: abs(r["ppm"])):
        frac = r["label"][-2:]
        if r["status"] == "same":
            anchors.setdefault((r["g"], frac), r)
        if r["g"].startswith("A_") and r["status"] == "other":
            anchors.setdefault((r["form"], frac), r)
    ordered = (
        [r for r in unc if r["g"] != "A_start"]
        + list(anchors.values())
        + [r for r in unc if r["g"] == "A_start"]
    )
    assert len(ordered) == len({(r["file"], r["scan"]) for r in ordered})
    return ordered


def source(p, r):
    usi = f"mzspec:PXD041543:{r['file']}:scan:{r['scan']}"
    path = p / "proxi" / f"{r['file']}_{r['scan']}.json"
    return path, usi


def retrieval(p, wide=False):
    (p / "proxi").mkdir(exist_ok=True)

    def get(r):
        path, usi = source(p, r)
        if path.exists():
            return True
        url = BASE + quote(usi) + "&resultType=full"
        res = subprocess.run(
            [
                "curl",
                "-fsSL",
                "--connect-timeout",
                "12",
                "--max-time",
                "55",
                "--max-filesize",
                "450000",
                url,
            ],
            capture_output=True,
        )
        try:
            d = json.loads(res.stdout)[0]
            assert d["status"] == "READABLE" and d["usi"] == usi
            assert len(d["mzs"]) == len(d["intensities"]) > 0
        except Exception:
            return False
        path.write_bytes(res.stdout)
        return True

    jobs = selected(p, wide)
    for i in range(3):
        if not jobs:
            break
        print(i, len(jobs), flush=True)
        with concurrent.futures.ThreadPoolExecutor(max_workers=6) as pool:
            result = list(pool.map(get, jobs))
        jobs = [r for r, ok in zip(jobs, result) if not ok]
        if jobs:
            time.sleep(3)
    print("unavailable", len(jobs), flush=True)


if __name__ == "__main__":
    retrieval(Path(sys.argv[1]), "--wide" in sys.argv)

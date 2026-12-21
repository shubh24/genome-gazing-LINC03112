"""Download only spectra from a deterministic E113 selection."""

import json
import http.client
import threading
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import quote

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "aneuralfractions"))
from retrieve import BASE, source


def selection(p, start):
    chosen = set(Path("frozen.txt").read_text().split())
    all_scans = json.loads((p / "scans.json").read_text())["selected"]
    assert len(all_scans) == 133 and len(chosen) == 66
    return [r for i, r in enumerate(all_scans) if i >= start and str(i + 1) in chosen]


def batch(p, start=0):
    jobs = selection(p, start)
    (p / "proxi").mkdir(exist_ok=True)

    def one(r):
        path, usi = source(p, r)
        if path.exists():
            return True
        try:
            if not getattr(local, "conn", None):
                local.conn = http.client.HTTPSConnection("www.ebi.ac.uk", timeout=20)
            local.conn.request(
                "GET",
                "/pride/proxi/archive/v0.1/spectra?usi="
                + quote(usi)
                + "&resultType=full",
                headers={"Accept": "application/json"},
            )
            result = local.conn.getresponse()
            data = result.read(450001)
            assert result.status == 200 and len(data) <= 450000
            spec = json.loads(data)[0]
            assert spec["status"] == "READABLE" and spec["usi"] == usi
            assert len(spec["mzs"]) == len(spec["intensities"]) > 0
            path.write_bytes(data)
            print("Retrieved", r["status"], flush=True)
            return True
        except Exception as ex:
            print(type(ex).__name__, flush=True)
            if getattr(local, "conn", None):
                local.conn.close()
                local.conn = None
            return False

    local = threading.local()
    with ThreadPoolExecutor(max_workers=1) as pool:
        list(pool.map(one, reversed(jobs)))


def get(p, start=0):
    jobs = selection(p, start)
    (p / "proxi").mkdir(exist_ok=True)

    def fetch(r):
        path, usi = source(p, r)
        if path.exists():
            return True
        url = BASE + quote(usi) + "&resultType=full"
        res = subprocess.run(
            [
                "curl",
                "-fsSL",
                "--connect-timeout",
                "9",
                "--max-time",
                "50",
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
        print(r["status"], "OK", flush=True)
        return True

    for i in range(3):
        if not jobs:
            break
        with ThreadPoolExecutor(max_workers=1 if start == 89 else 2) as pool:
            jobs = [r for r, ok in zip(jobs, pool.map(fetch, jobs)) if not ok]
        if jobs:
            time.sleep(2)
    print("unavailable", len(jobs))


if __name__ == "__main__":
    if "--batch" in sys.argv:
        batch(Path(sys.argv[1]), int(sys.argv[2]))
    else:
        get(Path(sys.argv[1]), int(sys.argv[2]) if len(sys.argv) > 2 else 0)

"""Convert each verified Thermo file to MS2 MGF using the checked local reader."""

import argparse
import json
import subprocess
import time
from pathlib import Path

from fetch import verified


def members(root, group):
    index = json.loads((root / "list.json").read_text())
    data = {
        r["fileName"]: r
        for r in index
        if r["fileName"].startswith(group + "_") and r["fileName"].endswith(".raw")
    }
    assert len(data) == {"NGN2": 6, "prenatal_cortex": 3, "adult_cortex": 5}[group]
    return data


def run(root, r, group, wait):
    entries = members(root, group)
    while entries:
        for name, record in entries.copy().items():
            path = root / name
            if not path.exists() or path.stat().st_size != record["fileSizeBytes"]:
                if wait:
                    continue
                raise ValueError("Incomplete " + name)
            assert verified(path, record), name
            dest = path.with_suffix(".mgf")
            print("Verified", name, flush=True)
            if not dest.exists():
                temp = path.with_suffix(".tmp.mgf")
                subprocess.run(
                    [
                        r / "runtime/dotnet",
                        r / "reader/ThermoRawFileParser.dll",
                        "-i=" + str(path),
                        "-f=0",
                        "-L=2",
                        "-b=" + str(temp),
                    ],
                    check=True,
                )
                assert temp.stat().st_size > 0
                temp.replace(dest)
            print("Converted", name, dest.stat().st_size, flush=True)
            del entries[name]
        if entries:
            time.sleep(4)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("root", type=Path)
    p.add_argument("reader", type=Path)
    p.add_argument("group", default="NGN2", nargs="?")
    p.add_argument("--wait", action="store_true")
    args = p.parse_args()
    run(args.root.resolve(), args.reader.resolve(), args.group, args.wait)

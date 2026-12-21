"""Read the measured MS2 spectra, compare peptide fragments, and retain small counts."""

import argparse
import json
import re
import time
from pathlib import Path

from convert import members
from fetch import verified
from model import (
    FORMS,
    candidates,
    digest,
    passes,
    score,
    top_peaks,
)


def read_mgf(path):
    # Read metadata before decoding the peaks, which are only needed when the mass fits.
    data = path.read_bytes()
    assert data.count(b"BEGIN IONS") == data.count(b"END IONS")
    count = data.count(b"BEGIN IONS")
    last = 0
    seen = 0
    for hit in re.finditer(rb"BEGIN IONS\s*.+?END IONS", data, re.DOTALL):
        block = hit[0]
        scan = int(re.search(rb"SCANS=(\d+)", block)[1])
        assert scan > last
        last = scan
        seen += 1
        mz = re.search(rb"PEPMASS=([\d.]+)", block)
        charge = re.search(rb"CHARGE=(\d+)\+", block)
        yield (
            scan,
            float(mz[1]) if mz else None,
            int(charge[1]) if charge else None,
            block,
        )
    assert count == seen


def analyze(root, group, wait=False):
    rawfiles = members(root, group)
    checks = []
    found = []
    while rawfiles:
        for name in list(rawfiles):
            source = root / name
            mgf = source.with_suffix(".mgf")
            if not mgf.exists():
                if wait:
                    continue
                raise FileNotFoundError(mgf)
            record = rawfiles.pop(name)
            assert verified(source, record)
            ms2 = missing = empty = compatible = 0
            for scan, mz, charge, block in read_mgf(mgf):
                ms2 += 1
                if not mz or not charge:
                    missing += 1
                    continue
                if not re.search(rb"\n[0-9]", block):
                    empty += 1
                    print("No fragment peaks", name, scan, flush=True)
                    continue
                labels = list(candidates(mz, charge))
                if labels:
                    compatible += 1
                    peaks = top_peaks(
                        [
                            tuple(map(float, line.split()[:2]))
                            for line in block.splitlines()
                            if line and line[:1].isdigit()
                        ]
                    )
                    for (seq, ac), iso, error in labels:
                        key = FORMS[seq, ac]
                        v = score(seq, ac, charge, peaks)
                        test = passes(len(seq), v)
                        found.append(
                            {
                                "group": group,
                                "file": name,
                                "scan": scan,
                                "charge": charge,
                                "mz": mz,
                                "label": key,
                                "seq": seq,
                                "ac": ac,
                                "iso": iso,
                                "ppm": error,
                                "cuts": v.cuts,
                                "fraction": v.fraction,
                                "score": v.score,
                                "b": v.b,
                                "y": v.y,
                                "first": int(test),
                                "peaks": peaks,
                            }
                        )
            print(name, ms2, missing, empty, compatible, flush=True)
            checks.append(
                [
                    name,
                    record["fileSizeBytes"],
                    record["checksum"],
                    digest(mgf),
                    ms2,
                    missing,
                    empty,
                    compatible,
                ]
            )
        if rawfiles:
            time.sleep(5)
    found.sort(key=lambda r: (r["file"], r["scan"], r["seq"], r["ac"]))
    (root / (group + ".json")).write_text(
        json.dumps({"checks": sorted(checks), "found": found})
    )
    return sorted(checks), found


if __name__ == "__main__":
    args = argparse.ArgumentParser()
    args.add_argument("root", type=Path)
    args.add_argument("group", nargs="?", default="NGN2")
    args.add_argument("--wait", action="store_true")
    a = args.parse_args()
    analyze(a.root, a.group, a.wait)

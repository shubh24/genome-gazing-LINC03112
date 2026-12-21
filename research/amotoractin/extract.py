"""Get a deterministic prefix of the scan list. Keep scan identifiers in scratch."""

import csv
import hashlib
import json
import struct
import sys
import zlib
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "aneuralfractions"))
from peptides import read
from precursor import H, forms

from fetch_scans import scan_paths


def prefix(p, n):
    with (p / "summary.txt").open() as f:
        summary = [r for r in csv.DictReader(f, delimiter="\t") if r["Experiment"]]
    reference = {r["file"]: r["sha256"] for r in read("../aneuralfractions/sources")}
    assert (
        hashlib.sha256((p / "summary.txt").read_bytes()).hexdigest()
        == reference["summary.txt"]
    )
    expected = {r["Raw file"]: r for r in summary[:n]}
    units = list(expected)
    total = sum(int(r["MS/MS"]) for r in expected.values())
    files = Counter()
    compressed = hashlib.sha256()
    decomp = hashlib.sha256()
    zobj = zlib.decompressobj(-15)
    prev = b""
    header = None
    ff = forms()
    target, g, s, ox, ac = ff[5]
    assert g == "A_start" and ox == ac == 1
    hits = []
    ordinal = 0
    valid = 0
    blocks = 0
    last = {}
    for path, _, _, size in scan_paths(p):
        if not path.exists() or path.stat().st_size != size:
            break
        data = path.read_bytes()
        blocks += 1
        compressed.update(data)
        if blocks == 1:
            data = data[30 + sum(struct.unpack("<HH", data[26:30])) :]
        dec = (prev + zobj.decompress(data)).split(b"\n")
        prev = dec.pop()
        if header is None:
            head = dec.pop(0)
            decomp.update(head + b"\n")
            header = head.rstrip().decode().split("\t")
            raw, scan, ident, seq, mz, mass, z, frag, analy, mod, exo, rev = [
                header.index(j)
                for j in [
                    "Raw file",
                    "Scan number",
                    "Identified",
                    "Sequence",
                    "m/z",
                    "Mass",
                    "Charge",
                    "Fragmentation",
                    "Mass analyzer",
                    "Modifications",
                    "Experiment",
                    "Reverse",
                ]
            ]
        for line in dec:
            decomp.update(line + b"\n")
            r = line.split(b"\t")
            label = r[exo].decode()
            file = r[raw].decode()
            assert file in expected and expected[file]["Experiment"] == label
            files[file] += 1
            ordinal += 1
            sn = int(r[scan])
            assert sn > last.get(file, 0)
            last[file] = sn
            charge = int(r[z])
            m = float(r[mass])
            if charge and m > 0 and m < float("inf"):
                valid += 1
                err = (m / target - 1) * 1e6
                if abs(err) <= 5:
                    assert abs(charge * (float(r[mz]) - H) - m) < 0.0001
                    assert r[frag] == b"HCD" and r[analy] == b"FTMS"
                    assert r[ident] in (b"+", b"-")
                    observed = r[seq].strip().decode() if r[ident] == b"+" else ""
                    modif = r[mod].strip().decode() if observed else ""
                    if observed == "EITALAPSTMK":
                        assert modif == "Unmodified"
                    cat = (
                        "actin"
                        if observed == "EITALAPSTMK"
                        else ("other" if observed else "unassigned")
                    )
                    hits.append(
                        dict(
                            file=file,
                            label=label,
                            pilot=file in units[:12],
                            scan=sn,
                            z=charge,
                            m=m,
                            ppm=err,
                            status=cat,
                            observed=observed,
                            mod=modif,
                        )
                    )
            if ordinal == total:
                break
        if ordinal == total:
            break
    print(ordinal, total, blocks, "of", n, flush=True)
    if ordinal < total:
        return False
    assert all(files[k] == int(r["MS/MS"]) for k, r in expected.items())
    if n == 48:
        assert (
            decomp.hexdigest() == read("../aneuralfractions/scan_source")[0]["sha256"]
        )
    if n >= 24:
        groups = {}
        for r in sorted(hits, key=lambda r: abs(r["ppm"])):
            if r["status"] != "unassigned":
                groups.setdefault((r["status"], r["label"]), r)
                if r["file"] in units[12:24]:
                    groups.setdefault(("early", r["status"], r["label"]), r)
        keep = [
            r
            for r in hits
            if r["file"] in units[:12]
            or r["status"] == "unassigned"
            or r in groups.values()
        ]
    else:
        keep = hits
    facts = [
        n,
        len({r["Experiment"][:-3] for r in expected.values()}),
        ordinal,
        valid,
        blocks,
        compressed.hexdigest(),
        decomp.hexdigest(),
    ]
    (p / "scans.json").write_text(
        json.dumps({"coverage": facts, "hits": hits, "selected": keep})
    )
    print(
        "Matches", len(hits), "Selected", len(keep), Counter(r["status"] for r in keep)
    )
    return True


if __name__ == "__main__":
    if not prefix(Path(sys.argv[1]), int(sys.argv[2])):
        raise SystemExit("Incomplete compressed prefix")

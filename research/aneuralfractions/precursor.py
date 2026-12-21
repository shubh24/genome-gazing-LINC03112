"""Measure precursor matches with and without a database assignment."""

import csv
import hashlib
import json
import math
import struct
import sys
import zipfile
import zlib
from bisect import bisect_left
from collections import Counter, defaultdict
from pathlib import Path

from fetch import URL, scan_paths
from peptides import FRACTIONS, A, digest, key, samples, write

RES = dict(
    zip(
        "ARNDCEQGHILKMFPSTWYV",
        [
            71.037113805,
            156.10111105,
            114.04292747,
            115.026943065,
            103.009184505 + 57.021463735,
            129.042593135,
            128.05857754,
            57.021463735,
            137.058911875,
            113.084063975,
            113.084063975,
            128.094963015,
            131.040484645,
            147.068413945,
            97.052763875,
            87.032028435,
            101.047678505,
            186.07931298,
            163.063328575,
            99.068413945,
        ],
    )
)
H = 1.0072764666
W = 18.01056468
OX = 15.99491462
AC = 42.01056468
CONTROLS = {
    "NDUFB1_tip": "ELQPSEEVTWK",
    "NDUFB1_anchor": "DHWVHVLVPMGFVIGCYLDR",
    "ATP5MK": "YFNSYTLTGR",
    "TOMM5_anchor": "VTPFILK",
    "PIGBOS1": "MQLVQESEEK",
}


def forms():
    seqs = dict(zip(("A_start", "A_core", "A_end"), digest(A)))
    seqs.update({"A_start_core": A[:34], "A_core_end": A[10:], **CONTROLS})
    ff = []
    for group, seq in seqs.items():
        for ox in range(1 + seq.count("M")):
            for ac in range(1 + int(group.startswith("A_start"))):
                mass = W + sum(RES[x] for x in seq) + ox * OX + ac * AC
                assert 0 < mass <= 4600
                ff.append((mass, group, seq, ox, ac))
    return sorted(ff)


def lines(p):
    with zipfile.ZipFile(p / "tail") as z:
        info = z.getinfo("search_1_6_14_0/msmsScans.txt")
    inflater = zlib.decompressobj(-15)
    prev = b""
    digest = hashlib.sha256()
    crc = total = 0
    for i, (path, _, _, n) in enumerate(scan_paths(p)):
        block = path.read_bytes()
        assert len(block) == n
        if i == 0:
            offset = 30 + sum(struct.unpack("<HH", block[26:30]))
            block = block[offset:]
        part = inflater.decompress(block)
        digest.update(part)
        crc = zlib.crc32(part, crc)
        total += len(part)
        rows = (prev + part).split(b"\n")
        prev = rows.pop()
        for row in rows:
            yield row.split(b"\t")
    assert inflater.eof and not prev and crc == info.CRC and total == info.file_size
    write(
        "scan_source",
        "archive member bytes sha256 crc32",
        [[URL, info.filename, total, digest.hexdigest(), crc]],
    )


def run(p):
    labels, pairs = samples(p)
    labels = {k.encode(): v for k, v in labels.items()}
    stats = defaultdict(Counter)
    hits = []
    ff = forms()
    write(
        "forms",
        "form target sequence oxidized acetylated neutral_Da",
        [[i, g, s, o, a, round(m, 7)] for i, (m, g, s, o, a) in enumerate(ff)],
    )
    rows = lines(p)
    h = next(rows)
    raw, scan, ident, seq, mz, mass, z, frag, analy, mod, exo, rev = [
        h.index(x.encode())
        for x in (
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
        )
    ]
    prev = {}
    for r in rows:
        label = labels[r[raw]]
        assert label == r[exo].decode()
        c = stats[r[raw]]
        c["scans"] += 1
        c["assigned"] += int(r[ident] == b"+")
        sn = int(r[scan])
        assert sn > prev.get(r[raw], 0)
        prev[r[raw]] = sn
        charge = int(r[z])
        m = float(r[mass])
        if charge == 0 or not math.isfinite(m):
            continue
        assert abs((float(r[mz]) - H) * charge - m) < 0.0001
        c["usable"] += 1
        if r[frag] != b"HCD" or r[analy] != b"FTMS":
            c["other_mode"] += 1
        j = bisect_left(ff, (m / 1.00002,))
        while j < len(ff) and ff[j][0] <= m / 0.99998:
            model, g, s, o, a = ff[j]
            ppm = (m / model - 1) * 1e6
            observed = r[seq].strip().decode()
            modif = r[mod].strip().decode()
            assert r[ident] in (b"+", b"-")
            same = (
                key(observed) == key(s)
                and ("Oxidation" in modif) == bool(o)
                and ("Acetyl" in modif) == bool(a)
            )
            status = ("same" if same else "other") if r[ident] == b"+" else "unassigned"
            hits.append(
                dict(
                    file=r[raw].decode(),
                    label=label,
                    scan=sn,
                    z=charge,
                    m=m,
                    form=j,
                    g=g,
                    ppm=ppm,
                    status=status,
                    observed=observed,
                    mod=modif,
                    reverse=bool(r[rev]),
                )
            )
            j += 1
    assert len(stats) == 48
    with (p / "summary.txt").open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["Experiment"]:
                assert int(r["MS/MS"]) == stats[r["Raw file"].encode()]["scans"]
    with (p / "hits.json").open("w") as f:
        json.dump(hits, f)
    coverage = []
    for frac in FRACTIONS:
        selected = [v for k, v in stats.items() if labels[k].endswith(frac)]
        t = sum(selected, Counter())
        coverage.append(
            [
                frac,
                len(selected),
                len(pairs),
                t["scans"],
                t["assigned"],
                t["usable"],
                t["scans"] - t["usable"],
                t["other_mode"],
            ]
        )
    write(
        "coverage",
        "fraction runs lines scans assigned usable excluded other_mode",
        coverage,
    )
    tabulate(hits, ff)


def tabulate(hits, ff):
    counts = []
    for cutoff in [5, 20]:
        for frac in FRACTIONS + ["both"]:
            for name in sorted({t[1] for t in ff} | {"A_all"}):
                r = [
                    j
                    for j in hits
                    if abs(j["ppm"]) <= cutoff
                    and (j["label"].endswith(frac) or frac == "both")
                    and (
                        j["g"] == name or (name == "A_all" and j["g"].startswith("A_"))
                    )
                ]
                kinds = [
                    [j for j in r if j["status"] == status]
                    for status in ("same", "other", "unassigned")
                ]
                counts.append(
                    [
                        cutoff,
                        frac,
                        name,
                        len(r),
                        *[len(sub) for sub in kinds],
                        *[len({j["label"][:-3] for j in sub}) for sub in [r] + kinds],
                    ]
                )
    write(
        "mass",
        "ppm fraction target scans same other unassigned lines same_lines other_lines unassigned_lines",
        counts,
    )
    agg = Counter(
        (
            j["form"],
            j["label"][-2:],
            j["z"],
            j["status"],
            j["observed"] if j["status"] == "other" else "",
        )
        for j in hits
        if abs(j["ppm"]) <= 5 and j["g"].startswith("A_")
    )
    write(
        "choices",
        "form fraction charge status accepted_other_sequence scans",
        [[*k, n] for k, n in sorted(agg.items())],
    )


if __name__ == "__main__":
    run(Path(sys.argv[1]))

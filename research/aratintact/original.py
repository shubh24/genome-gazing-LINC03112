"""E118. Scan original Thermo RAW data after conversion to centroided mzML."""

import array
import base64
import bisect
import collections
import itertools
import random
import re
import subprocess
import sys
import zlib
from pathlib import Path
from xml.etree import ElementTree as ET

# We adapt the E103 quality function to take the peptide and starting change.
# The thresholds and peak matching rule are the same.
from assignments import (
    ACETYL,
    HERE,
    ISO,
    MASS,
    SHIFTS,
    A,
    H,
    digest,
    neutral,
    read,
    score,
    write,
)


def quality(s, add, peaks, charge, tol):
    values = [MASS[x] for x in s]
    values[0] += add
    whole = neutral(s) + add
    pairs = []
    for pos, b in enumerate(itertools.accumulate(values[:-1]), 1):
        for side, m in [("b", b), ("y", whole - b)]:
            for z in range(1, min(charge, 2) + 1):
                mz = m / z + H
                j = bisect.bisect_left(peaks, mz - tol)
                while j < len(peaks) and peaks[j] <= mz + tol:
                    pairs.append((abs(peaks[j] - mz), j, side, pos, z))
                    j += 1
    used = set()
    marks = set()
    for _, j, side, pos, z in sorted(pairs):
        if j in used or (side, pos, z) in marks:
            continue
        marks.add((side, pos, z))
        used.add(j)
    left = {i for a, i, z in marks if a == "b"}
    right = {i for a, i, z in marks if a == "y"}
    cuts = left | right
    ok = (
        len(cuts) >= 6
        and len(left) >= 2
        and len(right) >= 2
        and min(cuts) <= 10
        and max(cuts) >= len(s) - 10
    )
    return len(cuts), int(ok), len(left), len(right), " ".join(map(str, sorted(cuts)))


def mzml(src):
    for event, node in ET.iterparse(src, events=["end"]):
        if node.tag.split("}")[-1] != "spectrum":
            continue
        num = int(re.search(r"scan=(\d+)", node.get("id"))[1])
        cv = {
            r.get("accession"): r.get("value") for r in node.iterfind(".//{*}cvParam")
        }
        level = int(cv["MS:1000511"])
        t = float(cv["MS:1000016"])
        assert level in (1, 2)
        params = (
            float(cv.get("MS:1000827", cv.get("MS:1000744", 0))),
            float(cv.get("MS:1000828", 7.5)),
            float(cv.get("MS:1000829", 7.5)),
            float(cv.get("MS:1000744", 0)),
            int(cv.get("MS:1000041", 0)),
        )
        arr = {}
        for b in node.findall(".//{*}binaryDataArray"):
            codes = {r.get("accession") for r in b.findall("{*}cvParam")}
            if "MS:1000514" in codes:
                key = "mz"
            elif "MS:1000515" in codes:
                key = "intensity"
            else:
                continue
            raw = base64.b64decode(b.findtext("{*}binary") or "")
            if "MS:1000574" in codes:
                raw = zlib.decompress(raw)
            else:
                assert "MS:1000576" in codes
            assert "MS:1000523" in codes or "MS:1000521" in codes
            a = array.array("d" if "MS:1000523" in codes else "f")
            a.frombytes(raw)
            if sys.byteorder != "little":
                a.byteswap()
            arr[key] = a
        n = int(node.get("defaultArrayLength"))
        if n:
            assert len(arr["mz"]) == len(arr["intensity"]) == n
            peaks = sorted(
                (m, v) for m, v in zip(arr["mz"], arr["intensity"]) if m > 0 and v > 0
            )
        else:
            peaks = []
        meta = (
            int("MS:1000127" in cv),
            int("MS:1000827" in cv and "MS:1000828" in cv and "MS:1000829" in cv),
        )
        yield num, t, level, params, [x[0] for x in peaks], [x[1] for x in peaks], meta
        node.clear()


def convert(p, group):
    filename = {"LHi": "LHi.raw", "PH": "PHi-10uL.raw"}[group]
    (a,) = [x for x in read(HERE / "archive.csv") if x["file"] == filename]
    f = p / filename
    assert f.stat().st_size == int(a["bytes"]) and digest(f) == a["sha1"]
    src = p / (group + ".mzML")
    if not src.exists():
        temp = p / (group + ".tmp.mzML")
        subprocess.run(
            [
                p / "runtime/dotnet",
                p / "reader/ThermoRawFileParser.dll",
                "-i=" + str(f),
                "-f=1",
                "-b=" + str(temp),
            ],
            check=True,
        )
        temp.replace(src)
    return src


def group_targets(group):
    known = {}
    byrow = {}
    for r in read(HERE / "controls.csv"):
        if r["group"] != group:
            continue
        seq = r["sequence"]
        add = ACETYL * int(r["acetyl"])
        name = "control_" + r["row"]
        key = known.setdefault((seq, add), name)
        byrow.setdefault(key, []).append((int(r["scan_first"]), int(r["scan_last"])))
    tests = {key: (seq, add) for (seq, add), key in known.items()}
    tests.update({"rat_" + tag: (A, add) for tag, add in SHIFTS.items()})
    for row in read(HERE / "alternative.csv"):
        if row["group"] == group:
            label = "thymosin_" + row["start"]
            tests[label] = (row["piece"], int(row["acetyl"]) * ACETYL)
            byrow[label] = [(int(row["first"]), int(row["last"]))]
    masses = {}
    for label, (s, delta) in tests.items():
        mass = neutral(s) + delta
        for z in range(3, 10):
            x = mass / z + H
            if 800 <= x <= 2000:
                masses[(label, z)] = tuple(x + i * ISO / z for i in range(3))
    return tests, byrow, masses


def find(mz, vals, targets):
    result = []
    for x in targets:
        i = bisect.bisect_left(mz, x)
        j = min(
            range(max(i - 1, 0), min(i + 1, len(mz))),
            key=lambda k: abs(mz[k] - x),
            default=-1,
        )
        if j < 0 or abs(mz[j] - x) > x * 15e-6:
            return None
        result.extend([round((mz[j] / x - 1) * 1e6, 5), round(vals[j], 3)])
    return result


def examine(src, group):
    tests, ranges, tgts = group_targets(group)
    surveys = collections.defaultdict(list)
    records = collections.defaultdict(list)
    stats = collections.Counter()
    last = -1
    parent = -1
    currents = {}
    for n, t, level, details, mz, ints, meta in mzml(src):
        assert n > last
        last = n
        stats["scans"] += 1
        stats["centroid"] += meta[0]
        if level == 1:
            parent = n
            stats["MS1"] += 1
            observed = {}
            if mz:
                stats["MS1_nonempty"] += 1
            for key, targets in tgts.items():
                values = find(mz, ints, targets)
                if values is not None:
                    observed[key] = True
                    surveys[key].append([n, round(t, 6), int(key in currents), *values])
            currents = observed
            continue
        stats["MS2"] += 1
        stats["has_bounds"] += int(meta[1])
        if not mz:
            continue
        stats["MS2_nonempty"] += 1
        center, lo, hi, selected, recorded_z = details
        if not center:
            continue
        stats["MS2_with_center"] += 1
        for key, targets in tgts.items():
            label, z = key
            nominal = int(any(abs(x - center) <= 7.5 for x in targets))
            isolated = int(any(center - lo <= x <= center + hi for x in targets))
            if not (nominal or isolated):
                continue
            rr = int(any(a <= n <= b for a, b in ranges.get(label, [])))
            recorded = int(
                recorded_z == z and any(abs(selected / x - 1) <= 15e-6 for x in targets)
            )
            seq, delta = tests[label]
            passes = []
            for tol in (0.05, 0.01):
                cuts, ok, b, y, positions = quality(seq, delta, mz, z, tol)
                passes.extend([cuts, ok, b, y, positions])
            nearby = int(key in currents)
            tail = ""
            if label.startswith(("rat_", "thymosin_")) and (nearby or passes[1]):
                rng = random.Random(1180302)
                shuffled = [
                    seq[0] + "".join(rng.sample(seq[1:-1], len(seq) - 2)) + seq[-1]
                    for _ in range(999)
                ]
                tail = sum(
                    quality(s, delta, mz, z, 0.05)[0] >= passes[0] for s in shuffled
                )
            records[key].append(
                [
                    n,
                    parent,
                    round(t, 6),
                    len(mz),
                    round(center, 6),
                    round(lo, 4),
                    round(hi, 4),
                    round(selected, 6),
                    recorded_z,
                    recorded,
                    nominal,
                    isolated,
                    rr,
                    nearby,
                    *passes,
                    tail,
                ]
            )
    print(group, stats)
    write(
        group + "_raw",
        "file sha256 scans centroid MS1 MS1_nonempty MS2 MS2_nonempty has_bounds MS2_with_center",
        [
            [src.name, digest(src, "sha256")]
            + [
                stats[k]
                for k in "scans centroid MS1 MS1_nonempty MS2 MS2_nonempty has_bounds MS2_with_center".split()
            ]
        ],
    )
    write(
        group + "_survey",
        "form z scan minute previous ppm0 signal0 ppm1 signal1 ppm2 signal2",
        [[*k, *row] for k, items in sorted(surveys.items()) for row in items],
    )
    write(
        group + "_fragments",
        "form z scan survey minute peaks center low_offset high_offset selected charge charge_mass_match nominal isolated reported_range survey_match cuts pass b y positions cuts01 pass01 b01 y01 positions01 shuffled_ge_of999",
        [[*k, *row] for k, items in sorted(records.items()) for row in items],
    )
    report(group)


def report(group):
    a = read(HERE / (group + "_survey.csv"))
    b = read(HERE / (group + "_fragments.csv"))
    rows = []
    tests, ranges, tgts = group_targets(group)
    for label, (seq, delta) in tests.items():
        sub = [r for r in a if r["form"] == label]
        seen = [r for r in b if r["form"] == label and int(r["isolated"])]
        both = [r for r in seen if int(r["survey_match"])]
        passed = [r for r in both if int(r["pass"])]
        rows.append(
            [
                label,
                len(seq),
                round(score(seq) / 190, 6),
                round(neutral(seq) + delta, 6),
                len(sub),
                sum(int(r["previous"]) for r in sub),
                len(seen),
                sum(int(r["charge_mass_match"]) for r in seen),
                sum(int(r["pass"]) for r in seen),
                len(both),
                len(passed),
                sum(int(r["reported_range"]) for r in passed),
                max([int(r["cuts"]) for r in seen], default=0),
                max([int(r["cuts"]) for r in both], default=0),
                sum(int(r["pass01"]) for r in both),
            ]
        )
    write(
        group + "_summary",
        "form length KD19 mass MS1_isotopes adjacent MS2_isolated MS2_reported_match MS2_pass MS2_survey MS2_survey_pass within_range_pass best_cuts best_survey_cuts MS2_survey_pass01",
        rows,
    )
    print(group, len(a), len(b), [r for r in rows if r[0].startswith("rat_")])


if __name__ == "__main__":
    p = Path(sys.argv[1])
    group = sys.argv[2]
    examine(convert(p, group), group)

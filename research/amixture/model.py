"""Score fragments after masking both possible competitors. No data access."""

import bisect
import csv
import random
import sys
from functools import lru_cache
from pathlib import Path
from typing import NamedTuple

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "aformula"))
import formula as f

sys.path.pop(0)
TOL = 20e-6
ISO = 1.00335484
MSO = f.mass(f.MSO)
NH3 = f.mass(f.AMMONIA)
H2O = f.mass(f.WATER)
CO = f.mass((1, 0, 0, 1, 0))
SEQ = {"A": f.SEQ["A"], "actin": f.SEQ["actin"], "ELLAVPDNYK": f.SEQ["other"]}
NAMES = tuple(SEQ)


def write(name, header, rows):
    with (ROOT / (name + ".csv")).open("w", newline="") as stream:
        c = csv.writer(stream, lineterminator="\n")
        c.writerow(header.split())
        c.writerows(rows)


class Ion(NamedTuple):
    mz: float
    cut: int
    kind: str
    name: str
    z: int


class Hit(NamedTuple):
    cuts: int
    fraction: float
    height: float
    both: int
    flag: int
    ions: tuple
    rank: int
    strongest: str


@lru_cache(None)
def neutral(s, modified):
    return f.mass(f.atoms(s, modified, modified))


def ions(s, modified, extent):
    total = neutral(s, modified)
    for i in range(1, len(s)):
        left = f.mass(f.atoms(s[:i], modified, modified, False))
        for charge in range(1, extent + 1):
            for kind, length, m in [("b", i, left), ("y", len(s) - i, total - left)]:
                yield Ion(f.mz(m, charge), i, kind, kind + str(length), charge)


@lru_cache(None)
def alternatives(target, z):
    masses = []
    for label, s in SEQ.items():
        if label == target:
            continue
        modified = label == "A"
        candidates = list(ions(s, modified, z))
        for q in range(1, z + 1):
            candidates.append(Ion(f.mz(neutral(s, modified), q), 0, "p", "pre", q))
        masses.extend(masked_peaks(candidates, modified, label))
    return sorted(masses)


def masked_peaks(candidates, modified, label):
    masses = []
    for ion in candidates:
        losses = [("", 0), ("H2O", H2O), ("NH3", NH3)]
        if modified and ion.kind in ("b", "p"):
            losses.append(("CH3SOH", MSO))
        for series, delta in (
            [(ion.name, 0), ("a" + ion.name[1:], CO)]
            if ion.kind == "b"
            else [(ion.name, 0)]
        ):
            for loss, sub in losses:
                for iso in range(3):
                    mz = ion.mz + (iso * ISO - delta - sub) / ion.z
                    if mz <= 0:
                        continue
                    key = f"{label}:{series}+{ion.z}"
                    if loss:
                        key += "-" + loss
                    if iso:
                        key += f"[iso{iso}]"
                    masses.append((mz, key))
    return sorted(masses)


def collision(mz, mask):
    # Reject even partially overlapping 20 ppm windows.
    low = mz * (1 - TOL) / (1 + TOL)
    high = mz * (1 + TOL) / (1 - TOL)
    start = bisect.bisect_left(mask, (low,))
    stop = bisect.bisect_right(mask, (high, "~"))
    return " ".join(k for m, k in mask[start:stop])


def potential(s, target, z, extent, loss=False):
    mask = alternatives(target, z)
    for ion in ions(s, target == "A", extent):
        if loss:
            if ion.kind != "b":
                continue
            ion = ion._replace(mz=ion.mz - MSO / ion.z, name=ion.name + "-CH3SOH")
        yield ion, collision(ion.mz, mask)


@lru_cache(None)
def diagnostic(s, target, z, extent, loss=False):
    return tuple(i for i, other in potential(s, target, z, extent, loss) if not other)


def data(points, limit=100):
    selected = sorted(points, key=lambda x: (-x[1], x[0]))[:limit]
    return (
        sorted((m, v, i + 1) for i, (m, v) in enumerate(selected)),
        sum(v for m, v in selected),
        selected[0][1],
    )


def fit(peaks, diagnostic):
    values, total, base = peaks
    used = set()
    cuts = set()
    kinds = set()
    names = []
    signal = 0.0
    strength = 0.0
    rank = 0
    strongest = ""
    for item in diagnostic:
        target = item.mz
        lo = bisect.bisect_left(values, (target * (1 - TOL),))
        if lo == len(values) or values[lo][0] > target * (1 + TOL):
            continue
        hi = bisect.bisect_right(values, (target * (1 + TOL), float("inf")))
        j = min(range(lo, hi), key=lambda k: values[k][2])
        if j in used:
            continue
        used.add(j)
        cuts.add(item.cut)
        kinds.add(item.kind)
        _m, v, r = values[j]
        signal += v
        names.append((item.name, item.z, item.cut))
        if v > strength:
            strength = v
            rank = r
            strongest = item.name + "+" + str(item.z)
    both = int(len(kinds) > 1)
    flag = int(len(cuts) >= 3 and both and strength >= 0.01 * base)
    return Hit(
        len(cuts),
        signal / total,
        strength / base,
        both,
        flag,
        tuple(names),
        rank,
        strongest,
    )


def shuffles():
    source = SEQ["A"]
    rng = random.Random("E112:fixed termini")
    seen = {source.replace("I", "L")}
    results = []
    while len(results) < 499:
        seq = "M" + "".join(rng.sample(source[1:-1], 8)) + "K"
        key = seq.replace("I", "L")
        if key in seen:
            continue
        seen.add(key)
        results.append(seq)
    return results

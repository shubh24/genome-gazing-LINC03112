"""Neutral monoisotopic masses, b/y fragment scoring and shuffled controls."""

import bisect
import csv
import hashlib
import math
import random
from collections import namedtuple
from functools import lru_cache
from pathlib import Path

# Unlabeled measurement. Cysteine was searched with carbamidomethyl protection.
MASS = dict(
    zip(
        "ARNDCEQGHILKMFPSTWYV",
        [
            71.037114,
            156.101111,
            114.042927,
            115.026943,
            103.009185 + 57.021464,
            129.042593,
            128.058578,
            57.021464,
            137.058912,
            113.084064,
            113.084064,
            128.094963,
            131.040485,
            147.068414,
            97.052764,
            87.032028,
            101.047679,
            186.079313,
            163.063329,
            99.068414,
        ],
    )
)
MASS["m"] = MASS["M"] + 15.994915
PROTON = 1.007276467
WATER = 18.010565
ISOTOPE = 1.003355
ACETYL = 42.010565


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def write(name, fields, rows):
    with open(name + ".csv", "w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(fields.split())
        out.writerows(rows)


def neutral(s, ac):
    return sum(map(MASS.__getitem__, s)) + WATER + ac * ACETYL


def variants(seq, nterm):
    forms = [seq]
    for i, aa in enumerate(seq):
        if aa == "M":
            forms.append(seq[:i] + "m" + seq[i + 1 :])
    for s in forms:
        yield s, 0
        if nterm:
            yield s, 1


def targets():
    a = dict(
        line.split()
        for line in Path("../aidentity/targets.txt").read_text().splitlines()
    )
    controls = {
        "ATP5I_P56385": ["MVPPVQVSPLIK", "YSALFLGVAYGATR"],
        "ATP5L_O75964": [
            "TPALVNAAVTYSK",
            "LATFWYYAK",
            "VELVPPTPAEIPR",
            "IVNSAQTGSFK",
            "EAVLNGLVATEVLMWFYVGEIIGK",
        ],
        "TMSB10_P63313": ["PDMGEIASFDK", "MADKPDMGEIASFDK", "ADKPDMGEIASFDK"],
        "TMSB15_P0CG34": ["PDLSEVEK", "MSDKPDLSEVEK", "SDKPDLSEVEK"],
        "ACTB_P60709": ["AGFAGDDAPR", "AVFPSIVGR", "DSYVGDEAQSK", "GILTLK"],
        "pTUNAR": ["MVITSENDEDR", "EESVLAMLGIIGTILNLIVIIFVYIYTTL"],
    }
    out = {}
    for k, v in a.items():
        if k.startswith("A_") or k == "extension_join":
            for form in variants(v, k in ("A_start", "A_start_middle", "A_full")):
                out[form] = k
    for key, values in controls.items():
        for v in values:
            if len(v) < 7:
                continue
            for form in variants(v, v.startswith(("M", "ADK", "SDK"))):
                out[form] = key
    return out


FORMS = targets()
MASSES = sorted((neutral(*form), form) for form in FORMS)
Cut = namedtuple("Cut", "score cuts fraction b y")


def candidates(mz, z):
    observed = (mz - PROTON) * z
    for iso in (0, 1, 2):
        corrected = observed - iso * ISOTOPE
        i = bisect.bisect_left(MASSES, (corrected * 0.999979,))
        for true, form in MASSES[i:]:
            if true > corrected * 1.000021:
                break
            ppm = (corrected / true - 1) * 1e6
            if abs(ppm) <= 20:
                yield form, iso, ppm


def top_peaks(raw):
    return sorted(sorted((p for p in raw if p[1] > 0), key=lambda p: -p[1])[:50])


def spectrum(seq, ac, z):
    pre = ac * ACETYL
    total = neutral(seq, ac)
    for i, aa in enumerate(seq[:-1], 1):
        pre += MASS[aa]
        for kind, m in (("b", pre), ("y", total - pre)):
            for charge in range(1, max(2, min(z, 3))):
                yield i, kind, m / charge + PROTON


def score(seq, ac, z, peaks):
    hits = set()
    cuts = set()
    b = []
    y = []
    for i, kind, mz in spectrum(seq, ac, z):
        j = bisect.bisect_left(peaks, (mz - 0.5,))
        while j < len(peaks) and peaks[j][0] <= mz + 0.5:
            if j not in hits:
                hits.add(j)
                cuts.add(i)
                (b if kind == "b" else y).append(i)
                break
            j += 1
    frac = sum(peaks[j][1] for j in hits) / sum(x[1] for x in peaks) if peaks else 0
    return Cut(len(cuts) / (len(seq) - 1) + frac, len(cuts), frac, b, y)


def passes(n, v):
    return v.cuts >= max(5, math.ceil((n - 1) * 0.60)) and v.fraction >= 0.15


@lru_cache(None)
def shuffles(seq):
    rng = random.Random("Duffy:" + seq)
    outputs = set()
    reduced = {seq.replace("I", "L")}
    for _ in range(8000):
        test = "".join(rng.sample(seq[:-1], len(seq) - 1)) + seq[-1]
        pattern = test.replace("I", "L")
        if pattern not in reduced:
            reduced.add(pattern)
            outputs.add(test)
        if len(outputs) == 499:
            break
    return sorted(outputs)


def tail(seq, ac, z, peaks, threshold):
    nulls = shuffles(seq)
    ge = sum(score(s, ac, z, peaks).score >= threshold for s in nulls)
    return len(nulls), ge, (ge + 1) / (len(nulls) + 1)

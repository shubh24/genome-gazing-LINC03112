"""Look for the mass of one predicted A chain with an internal disulfide."""

import csv
import hashlib
import itertools
import random
import sys
from bisect import bisect_left
from collections import Counter
from pathlib import Path

from get import HERE, wanted

sys.path.insert(0, str(HERE.parent / "aintactdev"))
from analyze import (
    ACETYL,
    OXYGEN,
    PPM,
    TOL,
    A,
    H,
    alist,
    ids,
    masslist,
    neutral,
    ppm,
    quality,
    records,
)


def table(name, header, rows):
    with (HERE / (name + ".csv")).open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header.split())
        w.writerows(rows)


LOSS = 2.015650
ISO = 1.003354835
GROUPS = {"HUES9": "POMCNEURONGuHCL.mzid.gz", "WA09": "CORTEXneuronsACN.mzid.gz"}
SHIFTS = {
    "bond": 0,
    "bond_oxygen": OXYGEN,
    "bond_acetyl": ACETYL,
    "bond_both": ACETYL + OXYGEN,
}
assert [i for i, x in enumerate(A, 1) if x == "C"] == [33, 38]


def predicted(seq, mod, charge):
    """Keep the bond intact. Only a b or y ion spanning both sites loses H2."""
    v = alist(seq, False, mod)
    total = neutral(v)
    for i, b in enumerate(itertools.accumulate(v[:-1]), 1):
        if 33 <= i < 38:
            continue
        for side, m, hasbond in [("b", b, i >= 38), ("y", total - b, i < 33)]:
            for z in range(1, min(2, charge) + 1):
                yield (side, i, z, hasbond, (m - LOSS * int(hasbond)) / z + H)


def match(seq, mod, charge, peaks, tol=TOL):
    choices = []
    for side, i, z, hasbond, m in predicted(seq, mod, charge):
        k = bisect_left(peaks, m - tol)
        while k < len(peaks) and peaks[k] <= m + tol:
            choices.append((abs(peaks[k] - m), k, side, i, z, hasbond))
            k += 1
    used = set()
    matched = set()
    for _, k, side, i, z, hasbond in sorted(choices):
        if k in used or (side, i, z, hasbond) in matched:
            continue
        used.add(k)
        matched.add((side, i, z, hasbond))
    b = {i for side, i, _, _ in matched if side == "b"}
    y = {i for side, i, _, _ in matched if side == "y"}
    cuts = b | y
    linked = {i for _, i, _, hasbond in matched if hasbond}
    ok = (
        len(cuts) >= 6
        and len(b) >= 2
        and len(y) >= 2
        and min(cuts) <= 10
        and max(cuts) >= len(seq) - 10
    )
    return len(cuts), int(ok), b, y, linked


def shuffles():
    rng = random.Random(109)
    pos = [i for i, x in enumerate(A) if i not in (0, len(A) - 1) and x != "C"]
    rest = [A[i] for i in pos]
    for _ in range(999):
        rng.shuffle(rest)
        new = list(A)
        for i, x in zip(pos, rest, strict=True):
            new[i] = x
        yield "".join(new)


def positions(x):
    return " ".join(str(i) for i in sorted(x))


def run(root):
    for r in wanted():
        raw = (root / r["file"]).read_bytes()
        assert hashlib.sha256(raw).hexdigest() == r["sha256"]
    prep = []
    for label, file in GROUPS.items():
        info, cam, assigned = ids(root / file)
        seqs = {s for asgn in assigned.values() for s, *_ in asgn}
        prep.append(
            [
                label,
                len(info),
                int(cam),
                len(seqs),
                sum(s.count("C") > 0 for s in seqs),
                sum(s.count("C") >= 2 for s in seqs),
            ]
        )
        if label == "HUES9":
            assert not cam
            files = sorted(info.values())
            calls = assigned
    table(
        "settings",
        "culture files fixed_Cys_addition chains with_cysteine two_or_more_cysteines",
        prep,
    )

    rows = []
    target = {
        (label, k): neutral(alist(A, False, d)) - LOSS + ISO * k
        for label, d in SHIFTS.items()
        for k in (0, 1, 2)
    }
    count = Counter()
    near = {k: float("inf") for k in target}
    coverage = []
    linear = neutral(alist(A, False, 0))
    for file in files:
        stats = Counter()
        for i, mz, z, peaks in records(root / file):
            obs = (mz - H) * z
            stats["scans"] += 1
            hit = calls.get((file, i), [])
            if hit:
                stats["assigned"] += 1
            if len(hit) == 1 and "C" in hit[0][0]:
                s, mods, zref, mref = hit[0]
                assert z == zref and abs(mz - mref) < 0.001
                assert s.count("C") == 1
                stats["Cys"] += 1
                v = masslist(s, mods)
                if abs(ppm(obs, neutral(v))) <= PPM:
                    stats["Cys_mass"] += 1
                    stats["Cys_pass"] += quality(v, peaks, z)[1]
            if 4650 <= obs <= 5030:
                stats["size"] += 1
            if abs(ppm(obs, linear)) <= PPM:
                stats["linear"] += 1
            for key, p in target.items():
                diff = ppm(obs, p)
                near[key] = min(near[key], abs(diff))
                if abs(diff) > PPM:
                    continue
                label, k = key
                count[key] += 1
                d = SHIFTS[label]
                cuts, passed, b, y, linked = match(A, d, z, peaks)
                strict = match(A, d, z, peaks, 0.01)
                n = sum(match(s, d, z, peaks)[0] >= cuts for s in shuffles())
                rows.append(
                    [
                        label,
                        k,
                        z,
                        f"{diff:.4f}",
                        len(peaks),
                        int(bool(hit)),
                        int(abs(ppm(obs, linear)) <= PPM),
                        cuts,
                        positions(b),
                        positions(y),
                        positions(linked),
                        passed,
                        strict[0],
                        strict[1],
                        n,
                    ]
                )
        coverage.append(
            [
                file,
                *[
                    stats[k]
                    for k in [
                        "scans",
                        "assigned",
                        "size",
                        "Cys",
                        "Cys_mass",
                        "Cys_pass",
                        "linear",
                    ]
                ],
            ]
        )
    table(
        "coverage",
        "file spectra assigned within_4650_5030_Da single_Cys single_Cys_mass single_Cys_pass linear_A_mass",
        coverage,
    )
    table(
        "masses",
        "model isotope_plus expected_Da nearest_abs_ppm matches",
        [
            [label, k, f"{mass:.6f}", f"{near[label, k]:.4f}", count[label, k]]
            for (label, k), mass in target.items()
        ],
    )
    table(
        "candidates",
        "model isotope_plus charge ppm peaks assigned linear_mass cuts b_sites y_sites linked_sites passed strict_cuts strict_pass shuffles_at_least",
        rows,
    )


if __name__ == "__main__":
    run(Path(sys.argv[1]))

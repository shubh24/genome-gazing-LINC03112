"""Score direct b/y fragment support. This is an exploratory screen."""

import itertools
import json
import random
import sys
from bisect import bisect_left
from collections import Counter, defaultdict
from functools import lru_cache
from hashlib import sha256
from pathlib import Path

from precursor import AC, OX, RES, H, W, forms, key, write
from retrieve import selected, source


@lru_cache(None)
def shuffles(s):
    s = key(s)
    mid = list(s[1:-1])
    rng = random.Random("PXD041543_" + s)
    alternatives = set()
    if len(mid) <= 6:
        alternatives = {
            s[0] + "".join(x) + s[-1] for x in itertools.permutations(mid)
        } - {s}
    else:
        while len(alternatives) < 99:
            rng.shuffle(mid)
            variant = s[0] + "".join(mid) + s[-1]
            if variant != s:
                alternatives.add(variant)
    return sorted(alternatives)[:99]


def match(m, peaks):
    i = bisect_left(peaks, m * (1 - 20e-6))
    return i < len(peaks) and peaks[i] <= m * (1 + 20e-6)


def bonds(s, ox, ac, z, peaks):
    masses = [RES[x] + (OX if x == "M" and ox else 0) for x in s]
    if ac:
        masses[0] += AC
    m = sum(masses) + W
    b = 0
    found = 0
    for a in masses[:-1]:
        b += a
        if any(
            match(f / c + H, peaks)
            for f in (b, m - b)
            for c in range(1, min(2, max(1, z - 1)) + 1)
        ):
            found += 1
    return found


def score(s, ox, ac, z, peaks):
    assert not ox or s.count("M") == 1
    n = bonds(s, ox, ac, z, peaks)
    alt = shuffles(s)
    best = max(bonds(t, ox, ac, z, peaks) for t in alt)
    return [
        len(s) - 1,
        n,
        len(alt),
        best,
        int(n >= 4 and n * 2 >= len(s) - 1 and n > best),
    ]


def run(p):
    ff = forms()
    rows = []
    checks = []
    summary = defaultdict(Counter)
    for wide in (False, True):
        for r in selected(p, wide):
            path, usi = source(p, r)
            m, g, s, o, a = ff[r["form"]]
            role = (
                "wide"
                if wide
                else "unassigned"
                if r["status"] == "unassigned"
                else "alternate"
                if r["status"] == "other"
                else "positive"
            )
            frac = r["label"][-2:]
            report = summary[role, g, frac]
            report["requested"] += 1
            if not path.exists():
                continue
            data = path.read_bytes()
            spec = json.loads(data)[0]
            assert spec["usi"] == usi and spec["status"] == "READABLE"
            attrs = {j["name"]: j.get("value") for j in spec["attributes"]}
            source_z = int(attrs.get("charge state") or 0)
            delta = float(attrs["selected ion m/z"]) - (r["m"] / r["z"] + H)
            report["readable"] += 1
            report["same_charge"] += int(source_z == r["z"])
            id = len(checks) + 1
            checks.append(
                [
                    id,
                    role,
                    g,
                    frac,
                    r["observed"] if role == "alternate" else "",
                    len(data),
                    sha256(data).hexdigest(),
                ]
            )
            for minint in (1, 0.1):
                cutoff = max(spec["intensities"]) * minint / 100
                peak = sorted(
                    mass
                    for mass, intens in zip(spec["mzs"], spec["intensities"])
                    if intens >= cutoff
                )
                test = score(s, o, a, r["z"], peak)
                old = [""] * 5
                if role == "alternate":
                    assert r["mod"] == "Unmodified"
                    old = score(r["observed"], 0, 0, r["z"], peak)
                    report["other_pass_" + str(minint)] += old[-1]
                report["pass_" + str(minint)] += test[-1]
                report["best_" + str(minint)] = max(
                    report["best_" + str(minint)], test[1]
                )
                rows.append(
                    [
                        id,
                        role,
                        g,
                        frac,
                        r["form"],
                        r["z"],
                        source_z,
                        round(delta, 6),
                        round(r["ppm"], 5),
                        minint,
                        len(peak),
                        *test,
                        *old,
                    ]
                )
    write(
        "spectra",
        "index role target fraction accepted_other_sequence bytes sha256",
        checks,
    )
    write(
        "scores",
        "index role target fraction form table_charge source_charge source_minus_table_mz ppm min_pct peaks bonds matched shuffles shuffle_best passed other_bonds other_matched other_shuffles other_shuffle_best other_passed",
        rows,
    )
    columns = "requested readable same_charge best_1 pass_1 other_pass_1 best_0.1 pass_0.1 other_pass_0.1"
    write(
        "screen",
        "role target fraction " + columns,
        [[*k, *[v[n] for n in columns.split()]] for k, v in sorted(summary.items())],
    )


if __name__ == "__main__":
    run(Path(sys.argv[1]))

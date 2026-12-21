"""Reduce chance matches from weak peaks in dense top-down spectra."""

import random
import sys
from collections import defaultdict
from pathlib import Path

from assignments import HERE, digest, read, write
from membrane import tests as membrane_tests
from original import convert, group_targets, mzml, quality


def strongest(mz, intensities):
    groups = defaultdict(list)
    for m, v in zip(mz, intensities):
        groups[int(m // 100)].append((v, m))
    return sorted(
        m for values in groups.values() for v, m in sorted(values, reverse=True)[:10]
    )


def shuffled(seq):
    rng = random.Random(1180302)
    return [
        seq[0] + "".join(rng.sample(seq[1:-1], len(seq) - 2)) + seq[-1]
        for _ in range(999)
    ]


def jobs(group):
    def rows(data):
        return read(HERE / f"{group}_{data}.csv")

    tests, _, ts = group_targets(group)
    targets = {(tag, z): (*tests[tag], v) for (tag, z), v in ts.items()}
    selection = defaultdict(dict)
    for row in rows("comparison"):
        name = row["form"]
        kind = "A" if name.startswith("rat_") and int(row["survey_match"]) else "near"
        selection[int(row["scan"])][name, int(row["z"])] = kind
    for row in rows("paired_fragments"):
        selection[int(row["scan"])].setdefault((row["form"], int(row["z"])), "extended")
    for row in rows("fragments"):
        if row["form"].startswith("control_") and all(
            int(row[k])
            for k in ("survey_match", "charge_mass_match", "reported_range", "isolated")
        ):
            selection[int(row["scan"])][row["form"], int(row["z"])] = "known"
        tag, z = row["form"], int(row["z"])
        if tag.startswith("rat_") and any(
            abs(float(row["selected"]) / v - 1) <= 15e-6 for v in ts[tag, z]
        ):
            selection[int(row["scan"])].setdefault((tag, z), "mass")
        if group == "PH" and tag == "control_229" and row["scan"] == "6278":
            selection[6278][tag, z] = "miss"
    refs = membrane_tests()
    for row in rows("membrane_fragments"):
        if int(row["selected"]) or (
            row["shuffled_ge_of999"] and int(row["shuffled_ge_of999"]) <= 5
        ):
            name = row["gene"] + "_" + row["form"]
            z = int(row["z"])
            targets[name, z] = refs[row["gene"], row["form"], z]
            selection[int(row["scan"])][name, z] = "other"
    return selection, targets


def assess(src, group):
    (a,) = read(HERE / f"{group}_raw.csv")
    assert digest(src, "sha256") == a["sha256"]
    selection, refs = jobs(group)
    out = []
    cache = {}
    for n, t, level, params, mz, ints, _ in mzml(src):
        if n not in selection:
            continue
        assert level == 2
        strong = strongest(mz, ints)
        _, _, _, selected, charge = params
        for key, kind in selection[n].items():
            name, z = key
            seq, change, ts = refs[key]
            if seq not in cache:
                cache[seq] = shuffled(seq)
            deltas = [(selected / x - 1) * 1e6 for x in ts]
            ppm = min(deltas, key=abs)
            row = [
                kind,
                name,
                z,
                n,
                charge,
                round(selected, 6),
                round(ppm, 3),
                len(mz),
                len(strong),
            ]
            for peaks in (mz, strong):
                count, passed, *_ = quality(seq, change, peaks, z, 0.01)
                alt = sum(
                    quality(s, change, peaks, z, 0.01)[0] >= count for s in cache[seq]
                )
                row.extend([count, passed, alt])
            out.append(row)
    assert len(out) == sum(map(len, selection.values()))
    write(
        group + "_specificity",
        "kind form z scan charge selected closest_ppm peaks kept cuts01 pass01 shuffled_ge_of999 kept_cuts01 kept_pass01 kept_shuffled_ge_of999",
        out,
    )
    print(group, len(out))


if __name__ == "__main__":
    group = sys.argv[2]
    assess(convert(Path(sys.argv[1]), group), group)

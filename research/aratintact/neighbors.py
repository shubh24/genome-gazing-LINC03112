"""E118. Exploratory signal check with a weak lightest isotope."""

import bisect
import sys
from collections import defaultdict
from pathlib import Path

from assignments import HERE, ISO, digest, read, write
from original import convert, group_targets, mzml, quality


def runs(mz, intensities, targets):
    """Return each starting position for three consecutive isotope matches."""
    obs = {}
    for index, t in enumerate(targets):
        j = bisect.bisect_left(mz, t)
        k = (
            j - 1
            if j > 0 and (j >= len(mz) or abs(t - mz[j - 1]) < abs(t - mz[j]))
            else j
        )
        if k < len(mz) and abs(mz[k] - t) <= t * 15e-6:
            obs[index] = f"{index}={1e6 * (mz[k] / t - 1):.3f}/{intensities[k]:.1f}"
    return {
        i for i in range(len(targets) - 2) if i in obs and i + 1 in obs and i + 2 in obs
    }, " ".join(obs.values())


def assess(src, group):
    (archive,) = read(HERE / (group + "_raw.csv"))
    assert digest(src, "sha256") == archive["sha256"]
    tests, _, masses = group_targets(group)
    groups = {}
    refs = {}
    for (form, z), ts in masses.items():
        shifts = [0, -0.4, -0.2, 0.2, 0.4] if form.startswith("rat_") else [0]
        for shift in shifts:
            key = form, z, shift
            name = (
                "A"
                if form.startswith("rat_")
                else "known"
                if form.startswith("control_")
                else "thymosin"
            )
            groups[key] = (name, shift)
            refs[key] = tuple(ts[0] + (shift + i * ISO) / z for i in range(6))
    fields = "first first_repeat extended extended_repeat fragment main tight".split()
    counts = defaultdict(lambda: defaultdict(set))
    details = []
    fragments = []
    prev = {}
    current = {}
    paired = set()
    for n, minute, level, bounds, mz, ints, _ in mzml(src):
        if level == 1:
            prev = current
            current = {}
            paired = set()
            for key, ts in refs.items():
                modes, values = runs(mz, ints, ts)
                if not modes:
                    continue
                form, z, shift = key
                name = groups[key]
                current[key] = n, modes, values
                for k in (name, (form, shift)):
                    row = counts[k]
                    row["extended"].add(n)
                    if 0 in modes:
                        row["first"].add(n)
                    if key in prev:
                        row["extended_repeat"].add(n)
                        if 0 in modes and 0 in prev[key][1]:
                            row["first_repeat"].add(n)
                if key in prev and shift == 0:
                    paired.add(key)
                    if name[0] == "A":
                        details.append(
                            [
                                form,
                                z,
                                prev[key][0],
                                n,
                                round(minute, 6),
                                prev[key][2],
                                values,
                            ]
                        )
            continue
        center, lo, hi, _, charge = bounds
        if not center or not mz:
            continue
        for key in sorted(paired):
            form, z, shift = key
            if not any(center - lo <= t <= center + hi for t in refs[key]):
                continue
            seq, add = tests[form]
            count, main, *_ = quality(seq, add, mz, z, 0.05)
            count01, tight, *_ = quality(seq, add, mz, z, 0.01)
            for k in (groups[key], (form, shift)):
                row = counts[k]
                row["fragment"].add(n)
                if main:
                    row["main"].add(n)
                if tight:
                    row["tight"].add(n)
            if form.startswith("rat_"):
                fragments.append(
                    [
                        form,
                        z,
                        current[key][0],
                        n,
                        round(minute, 6),
                        round(center, 6),
                        charge,
                        count,
                        main,
                        count01,
                        tight,
                    ]
                )
    out = []
    for item, shift in sorted(set(groups.values()) | {(f, 0) for f in tests}):
        col = counts[item, shift]
        out.append(
            [item, shift]
            + ["" if (shift and k in fields[-3:]) else len(col[k]) for k in fields]
        )
    write(group + "_neighbors", "form shift_Da " + " ".join(fields), out)
    write(
        group + "_pairs",
        "form z previous survey minute previous_index_ppm_intensity current_index_ppm_intensity",
        details,
    )
    write(
        group + "_paired_fragments",
        "form z survey scan minute center charge cuts main cuts01 tight",
        fragments,
    )
    print(
        group,
        [r for r in out if r[0] in ("A", "known", "thymosin")],
        len(details),
        len(fragments),
    )


if __name__ == "__main__":
    g = sys.argv[2]
    assess(convert(Path(sys.argv[1]), g), g)

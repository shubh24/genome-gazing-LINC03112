"""Inspect the repeated PH selection near m/z 953.123."""

import sys
from pathlib import Path

from assignments import HERE, digest, read, write
from original import convert, group_targets, mzml


def spacing(p):
    src = convert(p, "PH")
    (rec,) = read(HERE / "PH_raw.csv")
    assert digest(src, "sha256") == rec["sha256"]
    peaks = group_targets("PH")[2]["rat_oxygen", 5]
    targets = {
        int(r["survey"]): int(r["scan"])
        for r in read(HERE / "PH_fragments.csv")
        if r["form"] == "rat_oxygen"
        and r["z"] == "5"
        and abs(float(r["selected"]) / peaks[0] - 1) <= 15e-6
    }
    out = []
    for n, t, level, params, mz, ints, _ in mzml(src):
        if n not in targets:
            continue
        assert level == 1
        for m, h in zip(mz, ints):
            if abs(m - peaks[0]) <= 0.50:
                match = " ".join(
                    str(i) for i, v in enumerate(peaks) if abs(m / v - 1) <= 15e-6
                )
                out.append(
                    [n, targets[n], round(t, 6), round(m, 6), round(h, 3), match]
                )
    write("PH_spacing", "survey scan minute mz intensity matches", out)
    for n, j in targets.items():
        rows = [r for r in out if r[0] == n]
        print(
            n,
            j,
            len(rows),
            [r[5] for r in rows if r[5]],
            sum(r[3] < peaks[0] and r[4] > 100000 for r in rows),
        )


if __name__ == "__main__":
    spacing(Path(sys.argv[1]))

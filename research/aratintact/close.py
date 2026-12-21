"""Check the isolation bounds, competing assignments, and near-isobaric thymosin forms."""

import re
import sys
from pathlib import Path

from assignments import HERE, books, read, write
from original import group_targets


def review(p, group):
    fs = read(HERE / (group + "_fragments.csv"))
    targets = group_targets(group)[2]
    reported = []
    for name, entries in books(p / "Result_files.zip"):
        if name != group:
            continue
        for i, entry in enumerate(entries, 1):
            m = re.search(
                r"precursor at m/z ([.0-9]+).*?\(#(\d+)\)- .*?\(#(\d+)\)",
                entry["Experiment Comment"],
            )
            assert m
            mz = float(m[1])
            lo, hi = map(int, m.groups()[1:])
            reported.append((i, lo, hi, mz, entry["Accession Number"]))
    ac = [r for r in read(HERE / "alternative.csv") if r["group"] == group]
    first, last = int(ac[0]["first"]), int(ac[0]["last"])
    high = []
    for r in fs:
        j = int(r["scan"])
        label = r["form"]
        z = int(r["z"])
        sel = float(r["center"])
        test = label.startswith("rat_") and r["survey_match"] == "1"
        thym = (
            label in ("rat_base", "thymosin_1", "thymosin_2")
            and first <= j <= last
            and z == 5
        )
        if not (test or thym):
            continue
        low = sel - float(r["low_offset"])
        top = sel + float(r["high_offset"])
        group_peaks = targets[label, z]
        inside = sum(low <= k <= top for k in group_peaks)
        broad = [v for v in reported if v[1] <= j <= v[2]]
        matched = [v for v in broad if abs(v[3] - sel) < 0.01]
        high.append(
            [
                label,
                z,
                j,
                r["survey"],
                r["minute"],
                r["center"],
                r["charge"],
                round(low, 6),
                round(top, 6),
                *(round(k, 7) for k in group_peaks),
                inside,
                r["survey_match"],
                r["cuts"],
                r["pass"],
                r["cuts01"],
                r["pass01"],
                r["shuffled_ge_of999"],
                len(broad),
                len(matched),
                " ".join(sorted(set(v[4] for v in matched))),
            ]
        )
    write(
        group + "_comparison",
        "form z scan survey minute center reported_z low high mono first second predicted_inside survey_match cuts pass cuts01 pass01 shuffled_ge_of999 overlapping_assignment_rows related_rows assignments",
        high,
    )


if __name__ == "__main__":
    review(Path(sys.argv[1]), sys.argv[2])

"""Check the two control assignments independently of screen.py scoring."""

import csv
import json
import sys
from bisect import bisect_left
from math import fsum
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "aintact"))
from review import AB40, AB42, MASS, WATER

TOL = 15e-6


def fragments(sequence):
    return [
        (
            k,
            fsum(MASS[x] for x in sequence[:k]),
            WATER + fsum(MASS[x] for x in sequence[k:]),
        )
        for k in range(1, len(sequence))
    ]


def accept(peaks, ions, length):
    def match(m):
        i = bisect_left(peaks, m * (1 - TOL))
        return i < len(peaks) and peaks[i] <= m * (1 + TOL)

    left = {k for k, b, _ in ions if match(b)}
    right = {k for k, _, y in ions if match(y)}
    cuts = left | right
    return (
        len(cuts) >= 6
        and min(len(left), len(right)) >= 2
        and min(cuts) <= 10
        and max(cuts) >= length - 10
    )


def audit(rows, label, sequence):
    ions = fragments(sequence)
    mass = WATER + fsum(MASS[x] for x in sequence)
    seen = set()
    passed = same = same_ok = exact = exact_ok = 0
    for _, file, scan, found, peaks, accession, listed, form in rows:
        if not any(k == label and abs(m - mass) <= mass * TOL for k, m in found):
            continue
        assert (file, scan) not in seen
        seen.add((file, scan))
        ok = int(accept(peaks, ions, len(sequence)))
        passed += ok
        if listed == sequence:
            assert accession == "sp|P05067|A4_HUMAN"
            same += 1
            same_ok += ok
            if form == sequence:
                exact += 1
                exact_ok += ok
        else:
            assert form != sequence
    return [
        label,
        len(seen),
        passed,
        same,
        same_ok,
        same - same_ok,
        exact,
        exact_ok,
        exact - exact_ok,
        f"{100 * exact_ok / exact:.2f}",
    ]


def main(selected):
    rows = json.loads(selected.read_text())
    results = [audit(rows, "Abeta40", AB40), audit(rows, "Abeta42", AB42)]
    with (HERE / "summary.csv").open() as f:
        main_counts = {r["target"]: r for r in csv.DictReader(f)}
    for line in results:
        ref = main_counts[line[0]]
        assert line[1:5] == [
            int(ref[k])
            for k in ("mass_compatible", "passed", "annotated_same", "passed_same")
        ]
    with (HERE / "control_eval.csv").open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            ["target", "mass_compatible", "passed", "same_chain", "same_passed", "same_missed", "unmodified", "unmodified_passed", "unmodified_missed", "unmodified_pass_percent"]
        )
        w.writerows(results)


if __name__ == "__main__":
    main(Path(sys.argv[1]))

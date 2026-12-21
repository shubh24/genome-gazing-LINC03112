"""Check two fragment rules after fixing the original 15 ppm precursor filter."""

import csv
import json
import sys
from bisect import bisect_left
from collections import defaultdict
from pathlib import Path

import screen

LIMITS = (10, 15, 25)
FIELDS = "target precursor_ppm fragment_ppm mass_compatible max_cuts passed_original passed_relaxed"


def count(ions, peaks, ppm):
    def match(mass):
        tolerance = mass * ppm / 1e6
        i = bisect_left(peaks, mass - tolerance)
        return i < len(peaks) and peaks[i] <= mass + tolerance

    b = [i for i, mass, _ in ions if match(mass)]
    y = [i for i, _, mass in ions if match(mass)]
    return len(set(b + y)), b, y


def calculate(source):
    assert screen.PPM == 15
    with open("summary.csv") as f:
        main = {row["target"]: row for row in csv.DictReader(f)}
    targets = defaultdict(list)
    for _, name, scan, found, peaks, *_ in json.loads(source.read_bytes()):
        for key, mass in found:
            expected = screen.EXPECTED[key]
            assert abs(mass - expected) <= expected * 15 / 1e6
        for key in {label for label, mass in found}:
            targets[key].append((name, scan, peaks))
    assert set(targets) == set(screen.FORMS) == set(main)
    output = []
    for key, (seq, delta) in screen.FORMS.items():
        spectra = targets[key]
        n = len(spectra)
        assert len({(name, scan) for name, scan, _ in spectra}) == n
        assert n == int(main[key]["mass_compatible"])
        ions = screen.getions(seq, delta)
        previous = (0, 0, 0)
        for ppm in LIMITS:
            highest = original = relaxed = 0
            for _, _, peaks in spectra:
                k, b, y = count(ions, peaks, ppm)
                highest = max(highest, k)
                original += int(screen.passes(k, b, y, len(seq)))
                relaxed += int(k >= 4 and bool(b) and bool(y))
            if ppm == 15:
                assert highest == int(main[key]["max_cuts"])
                assert original == int(main[key]["passed"])
            assert original <= relaxed <= n
            now = (highest, original, relaxed)
            assert all(a <= b for a, b in zip(previous, now))
            previous = now
            output.append([key, 15, ppm, n, *now])
    return output


if __name__ == "__main__":
    screen.output("sensitivity", FIELDS, calculate(Path(sys.argv[1]) / "selected.json"))

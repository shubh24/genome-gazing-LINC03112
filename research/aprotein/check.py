"""Check saved counts without a network connection."""

import csv
from collections import Counter
from pathlib import Path

from screen import EXPECTED, FORMS, fit, getions, passes


def table(name):
    with Path(name + ".csv").open() as f:
        return list(csv.DictReader(f))


chunks = table("chunks")
assert [int(x["number"]) for x in chunks] == list(range(151, 341))
for row in chunks:
    start = int(row["number"]) * 64000000
    assert (start, start + 63999999) == (int(row["byte_start"]), int(row["byte_end"]))
    assert len(row["sha256"]) == 64
for key, total in [
    ("spectra", 2059870),
    ("annotated", 970984),
    ("in_any_mass_window", 18891),
]:
    assert sum(int(r[key]) for r in chunks) == total

stats = {x["target"]: x for x in table("summary")}
assert list(stats) == list(FORMS)
assert [
    (int(r["mass_compatible"]), int(r["max_cuts"]), int(r["passed"]))
    for r in stats.values()
] == [
    (100, 3, 0),
    (75, 1, 0),
    (53, 2, 0),
    (36, 1, 0),
    (5210, 27, 438),
    (13417, 36, 954),
]
for key, (seq, delta) in FORMS.items():
    r = stats[key]
    assert abs(EXPECTED[key] - float(r["mass_Da"])) < 1e-6
    ions = getions(seq, delta)
    assert passes(*fit(ions, sorted(m for _, b, y in ions for m in [b, y])), len(seq))
    assert not passes(*fit(ions, []), len(seq))
    dist = [x for x in table("cut_counts") if x["target"] == key]
    assert sum(int(x["spectra"]) for x in dist) == int(r["mass_compatible"])
    for field, metric in [("passed", "passed"), ("same_sequence", "annotated_same")]:
        assert sum(int(x["spectra"]) for x in dist if x[field] == "1") == int(r[metric])
    assert max(int(x["cuts"]) for x in dist) == int(r["max_cuts"])
    tol = [x for x in table("sensitivity") if x["target"] == key]
    assert {int(x["fragment_ppm"]) for x in tol} == {10, 15, 25}
    assert (
        next(x["passed_original"] for x in tol if x["fragment_ppm"] == "15")
        == r["passed"]
    )
    if not key.startswith("Abeta"):
        assert all(x["passed_relaxed"] == x["passed_original"] == "0" for x in tol)
assert [(r["unmodified_passed"], r["unmodified"]) for r in table("control_eval")] == [
    ("392", "2935"),
    ("868", "9372"),
]
assert [r["remaining_count"] for r in table("competition")] == ["1", "0", "2"]
assert [int(x["at_least_observed"]) for x in table("permutation")] == [
    168,
    999,
    616,
    998,
]
assert all(x["any_shuffled_pass"] == "0" for x in table("permutation"))
assert Counter(int(r["passed"]) for r in table("best")) == {0: 4, 1: 2}
print("Intact A, controls and supporting checks verified in 2,059,870 spectra.")

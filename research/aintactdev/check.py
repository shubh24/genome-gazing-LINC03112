"""Offline consistency and synthetic recovery checks for the saved tables."""

import csv
import re
from pathlib import Path

from analyze import CAM, TARGETS, WATER, A, H, alist, neutral, quality

HERE = Path(__file__).resolve().parent


def read(name):
    with (HERE / (name + ".csv")).open() as stream:
        return list(csv.DictReader(stream))


def count(rows, key):
    return sum(int(row[key]) for row in rows)


def subset(rows, group):
    return [r for r in rows if r["group"] == group]


def verify():
    groups = ["WA09_cortical", "HUES9_hypothalamic"]
    coverage = read("coverage")
    controls = read("controls")
    matches = read("candidates")
    targets = read("targets")
    selected = read("sequences")
    spec = read("specificity")
    sources = read("inputs")
    competitors = read("competition")
    assert len({r["file"] for r in sources}) == len(sources)
    assert all(
        re.fullmatch("[0-9a-f]{64}", r["sha256"])
        and re.fullmatch("[0-9a-f]{40}", r["sha1"])
        for r in sources
    )
    assert {x["file"] for x in coverage} == {
        x["file"] for x in sources if x["file"].endswith(".mgf")
    }
    neural = [r for r in coverage if r["group"] in groups]
    assert (
        len(neural),
        count(neural, "spectra"),
        count(neural, "assigned"),
        count(neural, "compatible"),
        count(neural, "passed"),
    ) == (6, 90564, 8375, 7, 0)
    for g, n, f, signal, controls42, checked in [
        ("WA09_cortical", 56167, 4, 5, 33, 33),
        ("HUES9_hypothalamic", 34397, 2, 2, 28, 27),
    ]:
        sub = subset(coverage, g)
        assert (
            len(sub) == f
            and count(sub, "spectra") == n
            and count(sub, "compatible") == signal
        )
        row = next(r for r in subset(controls, g) if r["control"] == "exact42")
        assert (
            int(row["single_assignments"]),
            int(row["mass_compatible"]),
            int(row["passed"]),
        ) == (controls42, controls42, checked)
        assert len(subset(spec, g)) == 2
        for r in subset(spec, g):
            assert (
                int(r["controls"]) == controls42
                and int(r["passed_and_more_than_all"]) == checked
            )
            assert int(r["decoys"]) == 99 * int(r["controls"])
    assert (
        sum(
            int(r["passed"])
            for r in controls
            if r["group"] == "HUES9_hypothalamic" and r["control"] == "beta_endorphin"
        )
        == 65
    )
    assert (
        sum(int(r["decoys_passed"]) for r in spec if r["tolerance_Da"] == "0.05")
        == 2468
    )
    assert (
        sum(int(r["decoys_passed"]) for r in spec if r["tolerance_Da"] == "0.01") == 279
    )
    assert sorted(
        int(x["reported_cuts"]) for x in competitors if x["group"] in groups
    ) == [16, 19]
    assert max(int(x["cuts"]) for x in matches if x["group"] in groups) == 5
    assert (
        min(int(x["shuffles_at_least"]) for x in matches if x["group"] in groups) == 657
    )
    assert max(int(x["strict_cuts"]) for x in matches if x["group"] in groups) == 2
    for r in matches:
        b = set(r["b_sites"].split())
        y = set(r["y_sites"].split())
        assert len(b | y) == int(r["cuts"])
        assert (
            abs(float(r["error_ppm"])) <= 10 and 0 <= int(r["shuffles_at_least"]) <= 999
        )
    for g in {x["group"] for x in coverage}:
        modes = subset(targets, g)
        assert {x["target"] for x in modes} == set(TARGETS)
        assert count(modes, "mass_compatible") == count(
            subset(coverage, g), "compatible"
        )
        assert count(modes, "passed") == count(subset(coverage, g), "passed")
        assert count(modes, "study_setting") == 4
        for r in modes:
            name = r["target"]
            v = alist(A, *TARGETS[name])
            assert f"{neutral(v):.6f}" == r["neutral_Da"]
            hits = [x for x in subset(matches, g) if x["target"] == name]
            assert int(r["mass_compatible"]) == len(hits)
            assert int(r["passed"]) == count(hits, "passed")
            assert int(r["assigned"]) == count(hits, "assigned")
            assert int(r["max_cuts"]) == max((int(x["cuts"]) for x in hits), default=0)
        seq = subset(selected, g)
        assert len(seq) == 1 and count(seq, "full_A") == 0 and count(seq, "any8") == 0
    for cam, delta in TARGETS.values():
        v = alist(A, cam, delta)
        assert abs(neutral(v) - 4790.638533 - CAM * 2 * cam - delta) < 1e-5
        peaks = sorted(
            [sum(v[:i]) + H for i in range(1, len(A))]
            + [sum(v[i:]) + WATER + H for i in range(1, len(A))]
        )
        assert quality(v, peaks, 2)[:2] == (41, 1)
        assert quality(v, [], 2)[:2] == (0, 0)
    adult = read("adult_tables")
    assert len(adult) == 5 and count(adult, "assigned_spectra") == 22050
    assert count(adult, "peak_files_referenced") == 8
    assert list(map(int, read("adult_chains")[0].values())) == [5333, 92, 0, 0]
    assert {row["identification_file"] for row in adult} == {
        r["file"] for r in sources if r["group"] == "adult_brain"
    }
    print(
        "Verified PXD008795 counts for six neural files and synthetic recovery of all eight A forms."
    )


if __name__ == "__main__":
    verify()

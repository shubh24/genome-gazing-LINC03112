"""Test saved public counts and a known synthetic spectrum without raw files."""

import csv
import os
import sys
from pathlib import Path

root = Path(__file__).resolve().parent
os.chdir(root)
sys.dont_write_bytecode = True
import model


def table(name):
    with open(name + ".csv") as stream:
        return list(csv.DictReader(stream))


def total(rows, column):
    return sum(int(row[column]) for row in rows)


def check_model():
    forms = {(r["sequence"], int(r["acetyl"])): r["target"] for r in table("targets")}
    assert forms == model.FORMS
    for r in table("targets"):
        seq = r["sequence"]
        assert (
            abs(float(r["neutral_mass"]) - model.neutral(seq, int(r["acetyl"]))) < 1e-6
        )
    seqs = {target: s for (s, ac), target in forms.items() if not ac and s.isupper()}
    assert seqs["A_full"] == seqs["A_start"] + seqs["A_middle"] + seqs["A_end"]
    for key, size in [("A_start", 10), ("A_middle", 24), ("A_end", 8), ("A_full", 42)]:
        s = seqs[key]
        assert len(s) == size and len(model.shuffles(s)) == 499
        mz = model.neutral(s, 0) / 2 + model.PROTON
        assert any(
            q == (s, 0) and iso == 0 for q, iso, error in model.candidates(mz, 2)
        )
        peaks = sorted(
            (mz, 1.0) for _, kind, mz in model.spectrum(s, 0, 2) if kind == "y"
        )
        v = model.score(s, 0, 2, peaks)
        assert model.passes(size, v)
        complete = sorted((mz, 1.0) for _, _, mz in model.spectrum(s, 0, 2))
        assert model.score(s, 0, 2, complete).cuts == size - 1
        assert not model.passes(size, model.score(s, 0, 2, []))


def check_counts():
    coverage = table("coverage")
    assert len(coverage) == len({r["file"] for r in coverage}) == 14
    assert (
        total(coverage, "bytes") == 2110174984
        and total(coverage, "missing_charge_or_mz") == 0
    )
    assert all(
        len(r["raw_sha1"]) == 40 and len(r["mgf_sha256"]) == 64 for r in coverage
    )
    expected = {
        "NGN2": (6, 193596, 1, 477, 6, 197, [12, 65, 298, 16, 197]),
        "prenatal_cortex": (3, 87622, 2359, 141, 0, 68, [2, 5, 15, 6, 99]),
        "adult_cortex": (5, 45536, 0, 111, 0, 57, [1, 23, 0, 0, 391]),
    }
    assert total(coverage, "ms2") - total(coverage, "no_fragments") == 324394
    controls = [x["target"] for x in table("positive_controls")]
    individual = table("per_file")
    for group, (n, scans, empty, start, end, narrow, passing) in expected.items():
        files = [r for r in coverage if r["group"] == group]
        assert (len(files), total(files, "ms2"), total(files, "no_fragments")) == (
            n,
            scans,
            empty,
        )
        totals = {r["target"]: r for r in table("summary") if r["group"] == group}
        strict = {r["target"]: r for r in table("narrow") if r["group"] == group}
        assert set(totals) == set(strict) == set(model.FORMS.values())
        assert [int(totals[x]["passing_spectra"]) for x in controls] == passing
        assert int(strict["A_start"]["precursor_pairs"]) == narrow
        for label, r in totals.items():
            members = [
                x
                for x in individual
                if x["file"] in {f["file"] for f in files} and x["target"] == label
            ]
            assert len(members) == n
            for column in (
                "precursor_pairs",
                "prefilter",
                "shuffle_pass_pairs",
                "max_cuts",
            ):
                value = (
                    total(members, column)
                    if column != "max_cuts"
                    else max(int(x[column]) for x in members)
                )
                assert int(strict[label][column]) <= int(r[column]) == value
            if label not in controls:
                assert int(r["prefilter"]) == 0
            if label.startswith("A_"):
                assert int(r["precursor_pairs"]) == {
                    "A_start": start,
                    "A_end": end,
                }.get(label, 0)
    alternatives = table("competition")
    assert len(alternatives) == 10
    for row in alternatives:
        (best,) = [
            x
            for x in table("best")
            if (x["file"], x["scan"], x["target"])
            == (row["file"], row["scan"], row["target"])
        ]
        assert (
            float(best["score"]) == float(row["query_score"]) < float(row["best_score"])
        )
        if row["group"] == "prenatal_cortex" and row["target"] == "A_start":
            assert (
                best["cuts"],
                best["fraction_top50"],
                best["shuffles_at_least_as_good"],
            ) == ("6", "0.10331", "53")


def check_cysteine():
    controls = table("cys_controls")
    assert len(controls) == 11 and len({r["accession"] for r in controls}) == 10
    for row in table("cys_summary"):
        if row["target"] == "control":
            members = [
                r
                for r in table("cys_panel")
                if (row["group"], row["cysteine"]) == (r["group"], r["cysteine"])
            ]
            assert len(members) == 11
            for col in ("precursor_pairs", "prefilter", "shuffle_pass_pairs"):
                assert total(members, col) == int(row[col])
        else:
            assert int(row["prefilter"]) == 0
            expected = 0
            if row["group"] == "NGN2" and row["target"] == "A_end":
                expected = {"free": 1, "protected": 6}[row["cysteine"]]
                if row["cysteine"] == "free":
                    assert row["max_cuts"] == "0"
            assert int(row["precursor_pairs"]) == expected
    hits = table("cys_hits")
    alt = table("cys_competition")
    assert len(hits) == len(alt) == 7 and len({r["file"] for r in hits}) == 6
    assert all(
        x["sequence"] == "LLcGLLAER" and x["shuffles_at_least_as_good"] == "0"
        for x in hits
    )
    assert all(float(x["best_score"]) < float(x["query_score"]) for x in alt)


if __name__ == "__main__":
    check_model()
    check_counts()
    check_cysteine()
    print("E101 passed. Verified tables for 14 files and 324,394 usable spectra.")

"""Check the internal bond screen without downloads."""

import csv

from analyze_bond import (
    HERE,
    ISO,
    LOSS,
    SHIFTS,
    A,
    H,
    alist,
    match,
    neutral,
    predicted,
    shuffles,
)


def read(name):
    with (HERE / (name + ".csv")).open() as f:
        return list(csv.DictReader(f))


def verify():
    rows = read("coverage")
    assert len(rows) == 2
    prior = {
        r["file"]: r
        for r in read("../aintactdev/coverage")
        if r["group"] == "HUES9_hypothalamic"
    }
    assert set(prior) == {r["file"] for r in rows}
    for r in rows:
        prev = prior[r["file"]]
        assert all(r[k] == prev[k] for k in ("spectra", "assigned"))
        assert r["linear_A_mass"] == prev["compatible"] == "1"
    keys = "spectra assigned within_4650_5030_Da single_Cys single_Cys_mass single_Cys_pass linear_A_mass"
    assert [sum(int(r[k]) for r in rows) for k in keys.split()] == [
        34397,
        1989,
        2703,
        100,
        99,
        97,
        2,
    ]
    settings = read("settings")
    assert [tuple(r.values()) for r in settings] == [
        ("HUES9", "2", "0", "594", "19", "0"),
        ("WA09", "4", "1", "1977", "15", "3"),
    ]
    masses = read("masses")
    assert len(masses) == 12 and abs(LOSS - 2 * ISO - 0.008940) < 1e-6
    for label, d in SHIFTS.items():
        total = neutral(alist(A, False, d)) - LOSS
        if label == "bond":
            assert abs(total - 4788.622883) < 1e-6
            assert [z for z in range(1, 25) if 400 <= total / z + H <= 1600] == list(
                range(3, 13)
            )
        for k in range(3):
            (r,) = [
                r for r in masses if r["model"] == label and r["isotope_plus"] == str(k)
            ]
            assert f"{total + ISO * k:.6f}" == r["expected_Da"]
            assert int(r["matches"]) == (2 if label == "bond" and k == 2 else 0)
            assert (float(r["nearest_abs_ppm"]) <= 10) == (int(r["matches"]) > 0)
        ions = list(predicted(A, d, 2))
        sites = set(range(1, 42)) - set(range(33, 38))
        assert len(ions) == 144 and {i for _, i, *_ in ions} == sites
        for side, i, z, linked, m in ions:
            assert linked == ((side == "b" and i >= 38) or (side == "y" and i < 33))
            assert z in (1, 2)
        for i in sites:
            for z in (1, 2):
                assert (
                    abs(
                        sum((m - H) * z for _, j, q, _, m in ions if i == j and z == q)
                        - total
                    )
                    < 1e-6
                )
        assert match(A, d, 2, sorted(ion[-1] for ion in ions))[:2] == (36, 1)
        assert match(A, d, 2, [])[:2] == (0, 0)
    tests = list(shuffles())
    assert len(tests) == 999 and all(
        sorted(x) == sorted(A)
        and x[32] == x[37] == "C"
        and x[0] == A[0]
        and x[-1] == A[-1]
        for x in tests
    )
    rows = read("candidates")
    prev = [
        r
        for r in read("../aintactdev/candidates")
        if r["group"] == "HUES9_hypothalamic"
    ]
    assert len(rows) == len(prev) == 2
    assert [r["shuffles_at_least"] for r in rows] == ["882", "742"]
    for r, p in zip(rows, prev, strict=True):
        assert r["isotope_plus"] == "2" and r["model"] == "bond"
        assert (
            r["cuts"] == "2"
            and not r["b_sites"]
            and r["passed"] == r["strict_pass"] == "0"
        )
        assert set(r["linked_sites"].split()) == {
            i for i in r["y_sites"].split() if int(i) < 33
        }
        assert (
            r["peaks"] == p["peaks"]
            and r["charge"] == p["charge"] == "5"
            and r["linear_mass"] == "1"
        )
        measured = (1 + float(r["ppm"]) / 1e6) * (4788.622883 + 2 * ISO)
        assert abs(measured - (1 + float(p["error_ppm"]) / 1e6) * 4790.638533) < 2e-6
    print(
        "Verified E109 counts, E103 overlap and four simulated forms with an internal bond."
    )


if __name__ == "__main__":
    verify()

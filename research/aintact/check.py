"""Offline checks of the saved counts and the calculation. No downloads."""

import csv
from math import isclose

from review import AB40, AB42, HERE, A, Form, mass_cases, neutral, overlap, parse, score


def read(name):
    with (HERE / (name + ".csv")).open() as f:
        return list(csv.DictReader(f))


summary = {r["table"]: r for r in read("summary")}
assert set(summary) == {"S1", "S2", "shared", "union"}
for row in summary.values():
    assert sum(int(row[k]) for k in ["SwissProt", "TrEMBL", "VarSplic"]) == int(
        row["forms"]
    )
for k in ("forms", "SwissProt", "VarSplic", "TrEMBL", "APP_beta40", "APP_beta42"):
    assert sum(int(summary[n][k]) for n in ("S1", "S2")) == sum(
        int(summary[n][k]) for n in ("shared", "union")
    )
assert [int(summary[k]["forms"]) for k in ["S1", "S2", "shared", "union"]] == [
    6124,
    7510,
    5332,
    8302,
]
assert [
    int(summary["union"][k])
    for k in ["genes", "accessions", "distinct_chains", "APP_beta40", "APP_beta42"]
] == [995, 1052, 6317, 5, 6]
matches = read("matches")
assert {(r["table"], r["rule"]) for r in matches} == {
    (k, t) for k in summary for t in ["literal", "merge_I_L"]
}
assert all(
    [int(v) for v in list(x.values())[2:]] == [0, 0, 0, 0, 0, 5] for x in matches
)


def form(s):
    return Form("artificial", "test", "", "test", s, 1, len(s), neutral(s))


assert parse("M.(M)[Acetyl]Q(S)[15.994915]L.R") == "MQSL"
assert parse("." + A + ".") == A
assert overlap({"1": form(A), "2": form("K" + A)}, False) == [1, 1, 2, 2, 2, 42]
assert overlap({"1": form(A.replace("I", "L"))}, True)[0] == 1
assert overlap({"1": form(A.replace("I", "L"))}, False)[0] == 0
assert len(A) == 42 and isclose(neutral(A), 4790.638533, abs_tol=0.000001)
assert len(AB42) == 42 and len(AB40) == 40 and score(A) == 634
assert score(A[:18]) is None
ex = {r["form"]: r for r in read("controls")}
for r in ex.values():
    assert len(r["sequence"]) == int(r["last"]) - int(r["first"]) + 1
    assert "1" in (r["S1"], r["S2"])
assert ex["APP_1"]["sequence"] == AB40 and ex["APP_6"]["sequence"] == AB42
assert ex["MAP2_16"]["sequence"] != A[1:]
for x, (name, s, shift) in zip(read("masses"), mass_cases(), strict=True):
    mass = neutral(s) + shift
    assert x["test"] == name and x["expected_Da"] == f"{mass:.6f}"
    r = ex[x["nearest_form"]]
    assert x["nearest_Da"] == r["mass_Da"] and int(x["nearest_length"]) == len(
        r["sequence"]
    )
    diff = abs(float(r["mass_Da"]) - mass) / mass * 1e6
    assert abs(float(x["absolute_ppm"]) - diff) < 0.001
    assert int(x["within_15ppm"]) == int(diff <= 15)
    assert (
        int(x["same_chain_within_15ppm"])
        == int(diff <= 15 and s == r["sequence"])
        == int(name.startswith("APP_"))
    )
win = read("windows")
assert len(win) == 12
for r in win:
    assert int(r["at_least_A"]) == 0
    assert f"{score(ex[r['example_max']]['sequence']) / 190:.4f}" == r["max_KD_mean"]
    assert 0 < int(r["scorable"]) <= int(r["forms"])
assert [
    (int(r["forms"]), int(r["scorable"])) for r in win if r["table"] == "union"
] == [(8302, 8292), (200, 200), (3799, 3799)]
inv = read("inventory")
assert sum(int(x["files"]) for x in inv) == 825
assert [int(x["files"]) for x in inv if x["extension"] in (".zip", ".fasta")] == [
    206,
    1,
]
print(
    "Human brain S1 and S2 checks passed. 8302 unique form IDs, 8292 forms with scorable windows, 200 forms of length 42."
)

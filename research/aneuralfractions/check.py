"""Reconcile the E106 counts and fragment tests without downloads."""

from hashlib import sha256
from pathlib import Path

from peptides import A, digest, read, summary
from precursor import forms

src = {r["file"]: r for r in read("sources")}
assert (
    src["controls.csv"]["sha256"]
    == sha256(Path("../acontrols/controls.csv").read_bytes()).hexdigest()
)
for r in read("../acontrols/inputs"):
    if r["source"] in src:
        assert r["sha256"] == src[r["source"]]["sha256"]
assert int(read("scan_source")[0]["bytes"]) == 2209693586
counts = {r["metric"]: int(r["n"]) for r in read("counts")}
assert (
    counts["Ly_IL"] + counts["Sy_IL"] - counts["both_IL"]
    == counts["direct_IL"]
    == 81600
)
assert counts["rows"] == 83084 and counts["clean_rows"] == 82178
assert [r["sequence"] for r in read("target")] == digest(A) + [A[:34], A[10:], A]
assert not read("overlaps") and all(r["any_table_row"] == "0" for r in read("target"))
ctrl = read("controls")
matches = read("matches")
assert len(ctrl) == len({r["entry"] for r in ctrl}) == 214
for r in ctrl:
    hits = [t for t in matches if t["entry"] == r["entry"] and t["specific"] == "1"]
    assert all(t["uniprot_entries"] == "1" for t in hits)
    assert int(r["any_peptides"]) == len(hits)
    for label in ("lysate", "synaptic"):
        found = [t for t in hits if int(t[label + "_lines"]) > 0]
        assert len(found) == int(r[label + "_peptides"])
        assert sum(int(t["spans_anchor"]) for t in found) == int(r[label + "_anchor"])
    assert 0 <= int(r["higher_synaptic"]) <= int(r["pairs"]) <= 12
assert [list(r.values()) for r in read("summary")] == [
    list(map(str, r)) for r in summary(ctrl)
]
assert [read("summary")[0][j] for j in ["proteins", "lysate", "synaptic"]] == [
    "14",
    "3",
    "5",
]
coverage = read("coverage")
for r in coverage:
    assert int(r["usable"]) + int(r["excluded"]) == int(r["scans"])
    assert r["runs"] == "24" and r["lines"] == "12" and r["other_mode"] == "0"
assert sum(int(r["scans"]) for r in coverage) == 6283876
assert sum(int(r["usable"]) for r in coverage) == 3145230
ff = forms()
assert [
    [str(i), g, s, str(o), str(a), str(round(m, 7))]
    for i, (m, g, s, o, a) in enumerate(ff)
] == [list(r.values()) for r in read("forms")]
mass = {(int(r["ppm"]), r["fraction"], r["target"]): r for r in read("mass")}
for (ppm, frac, group), r in mass.items():
    assert int(r["scans"]) == sum(int(r[k]) for k in ("same", "other", "unassigned"))
    assert 0 <= int(r["lines"]) <= 12
    for k in ("scans", "same", "other", "unassigned"):
        if frac == "both":
            assert int(r[k]) == sum(int(mass[ppm, f, group][k]) for f in ("Ly", "Sy"))
        if group == "A_all":
            assert int(r[k]) == sum(
                int(w[k])
                for (u, v, g), w in mass.items()
                if u == ppm and v == frac and g.startswith("A_") and g != "A_all"
            )
        if ppm == 5:
            assert int(r[k]) <= int(mass[20, frac, group][k])
main = mass[5, "both", "A_all"]
assert [int(main[k]) for k in ("scans", "same", "other", "unassigned")] == [
    598,
    0,
    478,
    120,
]
choices = read("choices")
for frac in ("Ly", "Sy"):
    for status in ("same", "other", "unassigned"):
        assert sum(
            int(r["scans"])
            for r in choices
            if r["fraction"] == frac and r["status"] == status
        ) == int(mass[5, frac, "A_all"][status])
spectra = {r["index"]: r for r in read("spectra")}
assert len({r["sha256"] for r in spectra.values()}) == len(spectra)
scores = read("scores")
tests = read("screen")
assert len(scores) == 2 * len(spectra)
assert sum(int(r["requested"]) for r in tests) == 139
assert sum(int(r["readable"]) for r in tests) == len(spectra)
assert sum(int(r["requested"]) for r in tests if r["role"] == "unassigned") == 120
for t in tests:
    for pct in ("1", "0.1"):
        subset = [
            r
            for r in scores
            if r["min_pct"] == pct
            and all(r[k] == t[k] for k in ("role", "target", "fraction"))
        ]
        assert len(subset) == int(t["readable"])
        assert sum(r["table_charge"] == r["source_charge"] for r in subset) == int(
            t["same_charge"]
        )
        assert max([int(r["matched"]) for r in subset] + [0]) == int(t["best_" + pct])
        for prefix in ("", "other_"):
            assert sum(int(r[prefix + "passed"] or 0) for r in subset) == int(
                t[prefix + "pass_" + pct]
            )
            for r in subset:
                assert spectra[r["index"]]["role"] == r["role"]
                assert abs(float(r["ppm"])) <= (20 if r["role"] == "wide" else 5)
                if r[prefix + "passed"] == "":
                    assert r["role"] != "alternate" and prefix == "other_"
                    continue
                n, b, m = [
                    int(r[prefix + k]) for k in ("matched", "bonds", "shuffle_best")
                ]
                assert int(r[prefix + "passed"]) == int(n >= 4 and 2 * n >= b and n > m)
assert len(spectra) == 139
for k in ("1", "0.1"):
    assert sum(int(t["pass_" + k]) for t in tests if t["role"] == "positive") == 7
    assert sum(int(t["pass_" + k]) for t in tests if t["role"] != "positive") == 0
    assert sum(int(t["other_pass_" + k]) for t in tests) == 7
print("E106 peptide and scan checks passed for", len(spectra), "spectra")

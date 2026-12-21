"""Check the saved aggregate results without spectra or network access."""

import csv
from prepare import HERE, inputs


def rows(name):
    with (HERE / name).open() as f:
        return list(csv.DictReader(f))


def num(row, fields):
    return tuple(int(row[x]) for x in fields.split())


def key(row):
    return (row["search"], row["run"])


counts = {key(r): r for r in rows("counts.csv")}
water = {key(r): r for r in rows("water.csv")}
ctrl = rows("controls.csv")
calls = rows("candidates.csv")
assert set(counts) == set(water)
assert len(inputs()) == 3
for k, r in counts.items():
    assert int(r["rank_one"]) >= int(r["targets"]) >= int(r["kept"])
    assert int(r["kept"]) >= int(r["C_spectra"]) >= int(r["C_10peaks"])
    assert int(water[k]["sequences"]) == int(r["sequences"])
    small = [v for v in ctrl if key(v) == k and v["category"] != "soluble"]
    lengths = [int(v["length"]) for v in small]
    assert num(r, "membrane membrane_le60 membrane_le42") == tuple(
        sum(n <= cut for n in lengths) for cut in [100, 60, 42]
    )
    for col, tag in zip(["A", "B", "long"], inputs()):
        found = [
            v
            for v in calls
            if v["target"] == tag
            and v["search"] == k[0]
            and k[1] in ("pooled", v["run"])
        ]
        assert int(r[col + "_top"]) == len(found)
        assert int(r[col + "_pass"]) == sum(int(v["kept"]) for v in found)
    if k[1] == "pooled":
        for col in "rank_one targets kept C_spectra C_10peaks MIF_loop A_top B_top long_top".split():
            assert int(r[col]) == sum(
                int(x[col])
                for a, x in counts.items()
                if a[0] == k[0] and a[1] != "pooled"
            )

for group, expected in {
    "ngout": (36088, 7, 1, 30),
    "ngfree": (35560, 11, 4, 30),
    "nggel": (37025, 582, 94, 31),
}.items():
    k = (group, "pooled")
    assert len([x for x in counts if x[0] == group]) == 7
    assert num(counts[k], "kept C_spectra C_sequences membrane") == expected
    assert num(
        counts[k],
        "A_top B_top long_top A_pass B_pass long_pass membrane_le60 membrane_le42",
    ) == (0, 2, 0, 0, 0, 0, 4, 0)
    assert num(water[k], "at_A could_reach_A") == (0, 0)
    panel = {x["gene"] for x in ctrl if key(x) == k and int(x["length"]) <= 60}
    assert panel == {"TOMM7", "PIGBOS1", "NDUFB1", "ATP5MK"}
assert all(
    int(r["kept"]) == (float(r["spectrum_q"]) <= 0.01 and float(r["peptide_q"]) <= 0.01)
    for r in calls
)
p = rows("precursors.csv")
assert len(p) == 12
for group, tail in [("protected", 6), ("gel", 7)]:
    rr = [r for r in p if r["setting"] == group]
    fields = "spectra A_start A_middle A_end A_start_middle A_middle_end A_full".split()
    assert [sum(int(r[k]) for r in rr) for k in fields] == [
        193596,
        477,
        0,
        tail,
        0,
        0,
        0,
    ]
tails = rows("tail.csv")
assert len(tails) == 7 and all(
    int(r["cuts"]) == 1 and not int(r["passed"]) for r in tails
)

assert len(counts) == 23
for run in ("F7", "pooled"):
    assert num(
        counts["soluble", run], "kept C_spectra membrane A_top B_top long_top"
    ) == (25835, 5743, 0, 0, 0, 0)
    assert {r["gene"] for r in ctrl if key(r) == ("soluble", run)} == {"LDHA", "GAPDH"}
assert all(r["run"] != "F3" for r in counts.values())
assert num(counts["nggel", "pooled"], "C_sequences C_10peaks") == (94, 572)
print("Verified Sage counts, the cysteine comparisons and the liquid control.")

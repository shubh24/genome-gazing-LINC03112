"""Check all saved summaries offline. Run in this directory."""

from collections import Counter

from identity import (
    LONG,
    ROOT,
    TARGETS,
    A,
    boundaries,
    check_extension,
    digest,
    models,
    normalize,
    rc,
    read,
    sub,
    translated,
)

assert __debug__
assert len(A) == 42 and len(LONG) == 60 and LONG.endswith(A)
assert list(TARGETS.values())[:3] == digest(A)
assert TARGETS["extension_join"] == digest(LONG)[1]
assert A == read(ROOT / "research/kozak/example.csv")[0][
    "predicted_A_with_stop"
].rstrip("*")
assert LONG in [a["sequence"] for a in read("genome.csv")]
assert "ALL_29834935.p2" in (ROOT / "research/peptide/coverage.tsv").read_text()
assert TARGETS["extension_join"] in (ROOT / "research/peptide/findings.txt").read_text()
check_extension([list(r.values()) for r in read("mapping.csv")])

for fname, method in [("boundaries", boundaries), ("models", models)]:
    assert [list(r.values()) for r in read(fname + ".csv")] == [
        list(map(str, row)) for row in method()
    ]
assert len(read("models.csv")) == 3
assert all(r["ATG"] == r["near_ATG"] == "0" for r in read("models.csv"))
assert sum(int(r["contains_full_extension"]) for r in read("models.csv")) == 2

sources = read("sources.csv")
assert len(sources) == 5 and all(
    len(r["sha256"]) == 64 and int(r["bytes"]) > 0 for r in sources
)
totals = list(read("totals.csv")[0].values())
assert list(map(int, totals)) == [455, 3209286105, 3049315783, 6098624108]

genome = read("genome.csv")
assert len(genome) == 34
for row in genome:
    query = TARGETS[row["query"]]
    assert normalize(row["sequence"]) == normalize(query)
    lo, hi = int(row["low1"]), int(row["high1"])
    assert hi - lo + 1 == len(query) * 3
    if row["query"] in ("H4", "HBB"):
        continue
    assert row["strand"] == "-" and row["chrom"] in {"chrX", "chrY"}
    # The corresponding X and Y segments also occur in E058. Check against
    # the X reference in the repository using a separate Python translation.
    assert translated(rc(sub(lo, hi))) == query == row["sequence"]
    assert translated(rc(sub(hi + 1, hi + 3))) == row["before"]
    assert translated(rc(sub(lo - 3, lo - 1))) == row["after"]
for k in TARGETS:
    if k not in ("H4", "HBB"):
        assert sorted(x["chrom"] for x in genome if x["query"] == k) == ["chrX", "chrY"]
assert Counter(r["sequence"] for r in genome if r["query"] == "H4") == {
    "DNIQGITK": 15,
    "DNLQGLTK": 1,
}
assert {r["strand"] for r in genome if r["query"] == "H4"} == {"+", "-"}
assert len([r for r in genome if r["query"] == "HBB" and r["chrom"] == "chr11"]) == 2

counts = read("catalogs.csv")
assert len(counts) == 3 * len(TARGETS)
for name, n in [("reviewed", 42545), ("GTEx", 2753535), ("relaxed", 389057)]:
    subset = [r for r in counts if r["source"] == name]
    assert {r["query"] for r in subset} == set(TARGETS) and all(
        int(r["records"]) == n for r in subset
    )
    assert (
        int(next(r["IL_tryptic_boundaries"] for r in subset if r["query"] == "HBB"))
        >= 2
    )
    for r in subset:
        if r["query"] in ("H4", "HBB"):
            continue
        assert (
            r["IL_contains"] == r["exact_contains"] == ("1" if name == "GTEx" else "0")
        )
        assert int(r["IL_entire_entry"]) == int(
            name == "GTEx" and r["query"] == "extended_full"
        )
        hit = next(
            x
            for x in read("boundaries.csv")
            if x["model"] == "GTEx60" and x["query"] == r["query"]
        )
        assert r["IL_tryptic_boundaries"] == (
            hit["tryptic_boundaries"] if name == "GTEx" else "0"
        )
print(
    "A identity verified. Three models, three sequence catalogs, and 34 genome matches including controls."
)

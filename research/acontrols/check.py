"""Check aggregate counts and the reference fragments. No network required."""

from pathlib import Path

from analyse import A, digest, read, summarize

rows = read("controls")
eligible = {r["entry"]: r for r in rows if r["gencode_genes"] == "1"}
matches = read("matches")
assert len(rows) == len({r["entry"] for r in rows}) == 354
assert len(eligible) == 290
assert len({(r["entry"], r["sequence_IL"]) for r in matches}) == len(matches)
for r in matches:
    assert "I" not in r["sequence_IL"] and len(r["sequence_IL"]) >= 7
    assert 1 <= int(r["regions"]) <= 7
    assert r["entry"] in eligible
    if r["specific"] == "1":
        assert r["gencode_genes"] == r["uniprot_entries"] == "1"
for a, r in eligible.items():
    own = [x for x in matches if x["entry"] == a]
    assert len(own) == int(r["observed_candidates"])
    specific = [x for x in own if x["specific"] == "1"]
    assert len(specific) == int(r["specific_fragments"])
    assert len([x for x in specific if x["fully_tryptic"] == "1"]) == int(
        r["digest_identified"]
    )
assert [list(r.values()) for r in read("summary")] == [
    list(map(str, v)) for v in summarize(rows)
]
short = [
    r
    for r in eligible.values()
    if r["membrane_segments"] == "1" and int(r["length"]) <= 60
]
assert len(short) == 14
assert {r["gene"] for r in short if int(r["specific_fragments"])} == set(
    "PIGBOS1 TOMM5 TOMM7 ATP5MJ ATP5MK NDUFB1".split()
)
assert {r["gene"] for r in short if int(r["anchor_match"])} == {"TOMM5", "NDUFB1"}
target = read("target")
assert [r["sequence"] for r in target] == [A, *digest(A)]
assert all(
    r["observed_regions"] == r["uniprot_entries"] == r["gencode_genes"] == "0"
    for r in target
)
assert all(len(r["sha256"]) == 64 for r in read("inputs"))
assert next(x for x in read("counts") if x["metric"] == "direct")["count"] == "111456"
assert all(s in Path("../peptide/findings.txt").read_text() for s in digest(A))
print(
    "Verified 354 short protein controls, 14 close membrane comparisons and 6 positives."
)

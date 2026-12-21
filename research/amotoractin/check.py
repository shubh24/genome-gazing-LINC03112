"""Reconcile the frozen tables without a network connection."""

from collections import Counter
from pathlib import Path
from compare import A, ACT, screen, read, summarize, total

choices, seqs = screen()
assert len(seqs) == 8 and abs(total(A) - total(ACT)) < 1e-6
for r in read("full_counts"):
    subset = [v for v in choices if r["fraction"] in ("all", v["fraction"])]
    counts = Counter()
    for v in subset:
        counts["actin" if v["accepted_other_sequence"] == ACT else v["status"]] += int(
            v["scans"]
        )
    assert all(int(r[k]) == counts[k] for k in ("actin", "other", "unassigned"))
    assert int(r["scans"]) == sum(counts.values())
assert list(read("full_counts")[-1].values()) == ["all", "440", "234", "135", "71"]
assert sum(int(r["scans"]) for r in read("assignments")) == 211
assert all(
    r["assigned_sequence"] != ACT or r["modifications"] == "Unmodified"
    for r in read("assignments")
)
coverage = read("coverage")[0]
assert [int(coverage[c]) for c in ("runs", "lines", "scans", "usable", "blocks")] == [
    24,
    12,
    3155797,
    1614192,
    42,
]
sources = read("sources")
scores = read("scores")
assert len(sources) == 133
frozen = Path("frozen.txt").read_text().split()
assert frozen == [r["number"] for r in sources if r["available"] == "1"]
assert len(frozen) == 66 and len(scores) == len(seqs) * 66
assert len({r["sha256"] for r in sources if r["available"] == "1"}) == 66
overlap = [r["E106_index"] for r in sources if r["E106_index"]]
assert len(overlap) == len(set(overlap)) == 20
prior = {
    r["index"]: r
    for r in read("../aneuralfractions/scores")
    if r["min_pct"] == "1" and r["form"] == "5"
}
assert len(prior) == 73 and all(prior[i]["role"] == "unassigned" for i in overlap)
for v in scores:
    n, best, bonds = [int(v[k]) for k in ("matched", "shuffle_best", "bonds")]
    assert int(v["passed"]) == int(n >= 4 and 2 * n >= bonds and n > best)
    assert int(v["different_bonds"]) <= n
    if v["sequence"] == A:
        assert all(v[k] == "0" for k in ("passed", "pass50", "pass100"))
assert [list(r.values()) for r in read("summary")] == [
    list(map(str, r)) for r in summarize(sources, scores)
]
subset = [
    r for r in sources if r["assignment"] == "unassigned" and r["available"] == "1"
]
actin = {r["number"]: r for r in scores if r["sequence"] == ACT}
strict = [
    s
    for s in subset
    if s["agreement"] == "1"
    and (v := actin[s["number"]])["passed"] == "1"
    and v["pass50"] == v["pass100"] == v["within_5"] == "1"
    and int(v["different_bonds"]) >= 3
]
assert len(strict) == 6
rec = next(
    r
    for r in read("repeats")
    if r["subset"] == "all"
    and r["assignment"] == "unassigned"
    and r["criterion"] == "strict"
    and r["candidate"] == ACT
)
assert rec["scans"] == "6" and rec["mass_groups"] == rec["lines"] == "3"
print("E113 frozen counts verified for 66 spectra, including 20 from E106")

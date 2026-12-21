"""Exploratory comparison with reviewed short rat membrane proteins."""

import csv
import math
import random
import sys
from collections import defaultdict
from pathlib import Path

from assignments import (
    HERE,
    ISO,
    SHIFTS,
    H,
    books,
    canon,
    clean,
    digest,
    neutral,
    read,
    score,
    write,
)
from original import convert, find, mzml, quality

URL = "https://rest.uniprot.org/uniprotkb/search?query=%28organism_id%3A10116%29%20AND%20%28reviewed%3Atrue%29%20AND%20%28length%3A%5B30%20TO%2060%5D%29&format=tsv&fields=accession,id,gene_names,length,sequence,ft_transmem,cc_tissue_specificity,ft_chain,ft_init_met&size=500"
UNIPROT_SHA = "0128b11fbe7f95de2297cd694b3ee083c2756701e376d730407436050b10a378"


def select(p):
    f = p / "rat60.tsv"
    assert digest(f, "sha256") == UNIPROT_SHA
    with f.open() as inp:
        rows = list(csv.DictReader(inp, delimiter="\t"))
    assert len(rows) == 28
    panel = []
    for row in rows:
        if not row["Transmembrane"]:
            continue
        seq = row["Sequence"]
        assert 30 <= len(seq) <= 60 and seq.startswith("M")
        panel.append(
            [
                row["Entry"],
                row["Gene Names"].split()[0],
                len(seq),
                round(score(seq) / 190, 6),
                seq,
            ]
        )
    assert len(panel) == 9
    write("membrane", "accession gene length KD19 sequence", sorted(panel))


def present(p):
    entries = read(HERE / "membrane.csv")
    counts = defaultdict(int)
    for name, rr in books(p / "Result_files.zip"):
        for r in rr:
            tag = name if name != "altprots" else r["File Name 2"]
            region = (
                tag
                if tag == "LHi"
                else ("PH" if tag in ("PH", "PHi-10uL") else "other")
            )
            seq = canon(clean(r["Sequence"]))
            pieces = {seq[j : j + 8] for j in range(len(seq) - 7)}
            for item in entries:
                query = canon(item["sequence"])
                gene = item["gene"]
                if any(s in query for s in pieces):
                    counts[gene, region, "piece"] += 1
                if seq == query:
                    counts[gene, region, "full"] += 1
                if seq == query[1:]:
                    counts[gene, region, "trim"] += 1
    out = [
        [g, r, *(counts[g, r, k] for k in ("piece", "full", "trim"))]
        for g in sorted(e["gene"] for e in entries)
        for r in ("LHi", "PH", "other")
    ]
    write("membrane_assignments", "gene group piece8 full no_initial_M", out)
    print([r for r in out if r[2]])


def tests():
    ts = {}
    for entry in read(HERE / "membrane.csv"):
        seq = entry["sequence"]
        for label, change in SHIFTS.items():
            mass = neutral(seq) + change
            for z in range(3, math.ceil(mass / 799) + 1):
                first = mass / z + H
                if 800 <= first <= 2000:
                    ts[entry["gene"], label, z] = (
                        seq,
                        change,
                        tuple(first + i * ISO / z for i in range(3)),
                    )
    return ts


def investigate(src, group):
    (archive,) = read(HERE / (group + "_raw.csv"))
    assert digest(src, "sha256") == archive["sha256"]
    refs = tests()
    by = defaultdict(lambda: defaultdict(set))
    out = []
    current = {}
    for n, time, level, params, mz, ints, _ in mzml(src):
        if level == 1:
            prev = current
            current = {}
            for key, (_, _, ts) in refs.items():
                values = find(mz, ints, ts)
                if values:
                    current[key] = (n, int(key in prev))
                    by[key[0]]["survey"].add(n)
                    if key in prev:
                        by[key[0]]["adjacent"].add(n)
            continue
        center, lo, hi, selected, charge = params
        if not center or not mz:
            continue
        for key, (parent, repeated) in current.items():
            seq, add, ts = refs[key]
            if not any(center - lo <= x <= center + hi for x in ts):
                continue
            gene, label, z = key
            ok = int(charge == z and any(abs(selected / x - 1) <= 15e-6 for x in ts))
            cuts, main, *_ = quality(seq, add, mz, z, 0.05)
            cuts01, tight, *_ = quality(seq, add, mz, z, 0.01)
            shuffled = ""
            if main:
                rng = random.Random(1180302)
                shuffled = sum(
                    quality(
                        seq[0] + "".join(rng.sample(seq[1:-1], len(seq) - 2)) + seq[-1],
                        add,
                        mz,
                        z,
                        0.05,
                    )[0]
                    >= cuts
                    for _ in range(999)
                )
            for name, flag in [
                ("fragment", True),
                ("selected", ok),
                ("main", main),
                ("tight", tight),
                ("repeated_main", main and repeated),
            ]:
                if flag:
                    by[gene][name].add(n)
            out.append(
                [
                    gene,
                    label,
                    z,
                    n,
                    parent,
                    repeated,
                    round(time, 6),
                    round(center, 6),
                    charge,
                    ok,
                    cuts,
                    main,
                    cuts01,
                    tight,
                    shuffled,
                ]
            )
    write(
        group + "_membrane_fragments",
        "gene form z scan survey previous minute center charge selected cuts main cuts01 tight shuffled_ge_of999",
        out,
    )
    names = "survey adjacent fragment selected main tight repeated_main"
    counts = [
        [g] + [len(by[g][k]) for k in names.split()]
        for g in sorted({k[0] for k in refs})
    ]
    write(group + "_membrane", "gene " + names, counts)
    print(group, len(out), counts)


if __name__ == "__main__":
    p = Path(sys.argv[1])
    label = sys.argv[2]
    if label == "select":
        select(p)
        present(p)
    else:
        investigate(convert(p, label), label)

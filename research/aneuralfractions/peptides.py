"""Check the published PXD041543 peptide table against human protein controls."""

import csv
import gzip
import math
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median

from fetch import GN, PROT, SHORT, URL

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "acontrols"))
from analyse import A, Proteome, digest, key, read, refs, sha, write

PANEL = Path("../acontrols/controls.csv")
MARKERS = {
    "P08247": "SYP",
    "P63027": "VAMP2",
    "P60880": "SNAP25",
    "P04406": "GAPDH",
    "P00338": "LDHA",
    "P16615": "ATP2A2",
    "A0A1B0GTB2": "TUNAR",
}
FRACTIONS = ["Ly", "Sy"]


def inputs(p):
    sources = [
        (p / n, URL, "search_1_6_14_0/" + n)
        for n in ["peptides.txt", "parameters.txt", "summary.txt"]
    ]
    sources += [
        (p / n, url, "")
        for n, url in [
            ("short.tsv.gz", SHORT),
            ("human.fasta.gz", PROT),
            ("gencode.fa.gz", GN),
        ]
    ]
    sources.append((PANEL, "../acontrols/controls.csv", ""))
    records = [
        [path.name, path.stat().st_size, sha(path.read_bytes()), link, member]
        for path, link, member in sources
    ]
    expected = {r["source"]: r["sha256"] for r in read("../acontrols/inputs")}
    assert all(r[2] == expected[r[0]] for r in records if r[0] in expected)
    write("sources", "file bytes sha256 url archive_member", records)


def samples(p):
    with (p / "summary.txt").open() as f:
        rows = [r for r in csv.DictReader(f, delimiter="\t") if r["Experiment"]]
    assert len(rows) == 48
    assert all(
        r["Enzyme"] == "Trypsin/P"
        and r["Fixed modifications"] == "Carbamidomethyl (C)"
        and r["Variable modifications"] == "Oxidation (M);Acetyl (Protein N-term)"
        for r in rows
    )
    labels = {r["Raw file"]: r["Experiment"] for r in rows}
    assert len(labels) == 48 and set(Counter(labels.values()).values()) == {2}
    pairs = {k[:-3] for k in labels.values()}
    assert len(pairs) == 12 and set(labels.values()) == {
        f"{v}_{a}" for a in FRACTIONS for v in pairs
    }
    return labels, sorted(pairs)


def observations(p, labels):
    stats = Counter()
    seen = defaultdict(set)
    intensity = defaultdict(Counter)
    all_peptides = set()
    totals = Counter()
    with (p / "peptides.txt").open() as f:
        h = next(f).rstrip().split("\t")
        cols = [
            (name, h.index("Identification type " + name), h.index("Intensity " + name))
            for name in sorted(set(labels.values()))
        ]
        rev, cont, ms, pro, raz = [
            h.index(n)
            for n in [
                "Reverse",
                "Potential contaminant",
                "MS/MS Count",
                "Proteins",
                "Leading razor protein",
            ]
        ]
        for line in f:
            r = line.rstrip("\r\n").split("\t")
            assert len(r) == len(h)
            stats["rows"] += 1
            s = key(r[0])
            all_peptides.add(s)
            if r[rev] or r[cont] or not r[pro] or r[raz].startswith("REV__"):
                continue
            stats["clean_rows"] += 1
            if len(s) < 7 or int(r[ms]) < 1:
                continue
            direct = [
                (label, float(r[j])) for label, i, j in cols if r[i] == "By MS/MS"
            ]
            if not direct:
                continue
            stats["direct_rows"] += 1
            for lab, x in direct:
                seen[s].add(lab)
                if x > 0:
                    totals[lab] += x
                    intensity[s][lab] += x
    stats["any_IL"] = len(all_peptides)
    stats["direct_IL"] = len(seen)
    for a in FRACTIONS:
        stats[a + "_IL"] = sum(
            any(l.endswith("_" + a) for l in loc) for loc in seen.values()
        )
    stats["both_IL"] = sum(stats[a + "_IL"] for a in FRACTIONS) - len(seen)
    assert len(totals) == 24
    write("counts", "metric n", stats.items())
    return all_peptides, seen, intensity, totals


def build(p):
    inputs(p)
    labels, pairs = samples(p)
    allp, seen, intensity, totals = observations(p, labels)
    index = defaultdict(list)
    for s in seen:
        index[s[:7]].append(s)

    def fragments(seq):
        return sorted(
            {
                s
                for i in range(len(seq) - 6)
                for s in index.get(seq[i : i + 7], [])
                if seq.startswith(s, i)
            }
        )

    un = Proteome(refs(p / "human.fasta.gz", False))
    gn = Proteome(refs(p / "gencode.fa.gz", True))
    with gzip.open(p / "short.tsv.gz", "rt") as f:
        short = {r["Entry"]: r for r in csv.DictReader(f, delimiter="\t")}
    with gzip.open(p / "human.fasta.gz", "rt") as f:
        canonical = {
            k.split("|")[1]: "".join(k.splitlines()[1:])
            for k in f.read().lstrip(">").split("\n>")
            if "-" not in k.split("|")[1]
        }
    target = []
    for s in [*digest(A), A[:34], A[10:], A]:
        q = key(s)
        target.append(
            [
                s,
                len(s),
                len(un.owners(q)),
                len(gn.owners(q)),
                int(q in allp),
                *[sum(l.endswith("_" + a) for l in seen.get(q, [])) for a in FRACTIONS],
            ]
        )
    write(
        "target",
        "sequence length uniprot_entries gencode_genes any_table_row lysate_lines synaptic_lines",
        target,
    )
    overlaps = [s for s in allp if len(s) >= 7 and s in key(A)]
    write(
        "overlaps",
        "sequence_IL direct_lines",
        [[s, len(seen.get(s, []))] for s in sorted(overlaps)],
    )
    controls = []
    matches = []
    panel = [
        r
        for r in read("../acontrols/controls")
        if int(r["membrane_segments"]) in (0, 1)
        and r["gencode_genes"] == "1"
        and float(r["max_brain_ntpm"] or -1) >= 1
    ]
    for r in panel + [{"entry": k, "gene": v} for k, v in MARKERS.items()]:
        acc = r["entry"]
        marker = acc in MARKERS
        seq = key(canonical[acc])
        group = (
            "marker"
            if marker
            else ("single" if r["membrane_segments"] == "1" else "no_segment")
        )
        if not marker:
            assert key(short[acc]["Sequence"]) == seq
        seg = re.findall(
            r"TRANSMEM (\d+)\.\.(\d+)", short.get(acc, {}).get("Transmembrane", "")
        )
        hits = []
        for s in fragments(seq):
            u = un.owners(s)
            g = gn.owners(s)
            ok = u == {acc} and (marker or g == {r["gene_id"]})
            inside = any(
                min(int(b), i + len(s)) - max(int(a) - 1, i) >= 7
                for a, b in seg
                for i in [seq.find(s)]
            )
            n = [sum(l.endswith("_" + a) for l in seen[s]) for a in FRACTIONS]
            matches.append(
                [acc, r["gene"], s, len(u), len(g), int(ok), *n, int(inside)]
            )
            if ok:
                hits.append((s, n, inside))
        counts = [sum(n[i] > 0 for s, n, inside in hits) for i in range(2)]
        anchor = [sum(n[i] > 0 and inside for s, n, inside in hits) for i in range(2)]
        paired = []
        for pair in pairs:
            x = pair + "_Ly"
            y = pair + "_Sy"
            ratios = [
                math.log2((intensity[s][y] / totals[y]) / (intensity[s][x] / totals[x]))
                for s, n, inside in hits
                if intensity[s][x] > 0 and intensity[s][y] > 0
            ]
            if ratios:
                paired.append(median(ratios))
        controls.append(
            [
                acc,
                r["gene"],
                group,
                len(seq),
                r.get("soluble_subset", ""),
                len(hits),
                *counts,
                *anchor,
                len(paired),
                sum(v > 0 for v in paired),
                round(median(paired), 4) if paired else "",
            ]
        )
    write(
        "controls",
        "entry gene group length soluble_subset any_peptides lysate_peptides synaptic_peptides lysate_anchor synaptic_anchor pairs higher_synaptic median_log2_synaptic_over_lysate",
        controls,
    )
    write(
        "matches",
        "entry gene sequence_IL uniprot_entries gencode_genes specific lysate_lines synaptic_lines spans_anchor",
        matches,
    )
    write(
        "summary",
        "min_length max_length group proteins any lysate synaptic both lysate_two synaptic_two lysate_anchor synaptic_anchor",
        summary(read("controls")),
    )


def summary(ctrl):
    for low, high in ((30, 60), (61, 90)):
        for group in ("single", "no_segment", "soluble_subset"):
            sel = [
                r
                for r in ctrl
                if low <= int(r["length"]) <= high
                and (
                    r["group"] == group
                    or (group == "soluble_subset" and r["soluble_subset"] == "1")
                )
            ]
            n = lambda col, cut=1: sum(int(r[col]) >= cut for r in sel)
            yield [
                low,
                high,
                group,
                len(sel),
                n("any_peptides"),
                n("lysate_peptides"),
                n("synaptic_peptides"),
                n("lysate_peptides") + n("synaptic_peptides") - n("any_peptides"),
                n("lysate_peptides", 2),
                n("synaptic_peptides", 2),
                n("lysate_anchor"),
                n("synaptic_anchor"),
            ]


if __name__ == "__main__":
    build(Path(sys.argv[1]))

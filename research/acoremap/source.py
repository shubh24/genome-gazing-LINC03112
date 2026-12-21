"""E117. Extract short aligned records, validate them, save changes and tree subsets."""
from __future__ import annotations

import csv
import hashlib
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
PANEL = HERE.parent / "kozak_mammals"
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE.parent / "pondaudit"))
from tail import CODE, rc, sequences
sys.path.pop(0)

TREE470_URL = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/multiz470way/hg38.470way.nh"
TREE470_SHA = "70eb8c4768986ddd6ecea8caeb1e6e3b00ef40c17c5308a32976b33217a22627"
E098 = sequences()
REF, PROTEIN = E098["hg38"]
TREES = ("cactus447", "multiz470")
HUMAN = "Homo_sapiens"


def read(path):
    with Path(path).open() as f:
        return list(csv.DictReader(f))


def write(output, name, header, rows):
    with (output / (name + ".csv")).open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        fields = header.split()
        w.writerow(fields)
        for row in rows:
            assert len(row) == len(fields), (name, fields, row)
            w.writerow(row)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def verified(folder):
    records = []
    for r in read(PANEL / "sources.csv"):
        name = r["name"]
        local = r["source"] == "repository"
        data = ((ROOT if local else folder) / name).read_bytes()
        if name in ("main.json", "multiz470way.json"):
            track = "cactus447way" if name == "main.json" else "multiz470way"
            data = json.dumps(json.loads(data)[track], sort_keys=True, separators=(",", ":")).encode()
        assert sha(data) == r["sha256"], name
        records.append((name, sha(data), r["source"]))
    assert sha((folder / "tree470").read_bytes()) == TREE470_SHA
    records.append(("tree470", TREE470_SHA, TREE470_URL))
    for name in ("research/kozak_mammals/coverage.csv", "research/kozak_mammals/species.csv",
                 "research/kozak_mammals/assemblies.csv", "comparisons.csv", "blocks.maf",
                 "research/adeep/sites.csv", "research/pondfish/fish.csv",
                 "research/animalstarts/sequences.csv","research/kozak_apes/primary.csv",
                 "research/kozak_apes/alternates.csv","research/kozak_apes/sites.csv",
                 "research/kozak_outgroups/sites.csv","research/kozak_mammals/intervals.csv"):
        records.append((name, sha((ROOT / name).read_bytes()), "repository"))
    return records


def maf(blocks, tags):
    # The input follows the positive strand of hg38. A uses the reverse strand.
    start, end = 2584025, 2584154
    parts = defaultdict(list)
    for block in blocks:
        rows = [s.split() for s in block if s.startswith("s ")]
        if not rows:
            continue
        ref = rows[0]
        assert ref[1] == "hg38.chrX" and ref[4] == "+"
        first = int(ref[2])
        last = first + int(ref[3])
        if first >= end or last <= start:
            continue
        cols = [i for i, b in enumerate(ref[-1]) if b != "-"]
        lo = cols[max(0, start - first)]
        hi = cols[end - first - 1] + 1 if last >= end else len(ref[-1])
        human = ref[-1][lo:hi].upper()
        assert start == max(2584025, first)
        start += len(human.replace("-", ""))
        for row in rows:
            name = row[1].split(".")[0]
            if name in tags:
                parts[name].append((human, row[-1][lo:hi].upper()))
    assert start == end
    for name in sorted(tags):
        h = rc("".join(a for a, b in parts[name]))
        s = rc("".join(b for a, b in parts[name]))
        yield name, pair(h, s)


def pair(human, aligned):
    assert human.replace("-", "") == REF
    assert len(human) == len(aligned)
    gaps = sum((a == "-") != (b == "-") for a, b in zip(human, aligned))
    return aligned.replace("-", ""), gaps


def alignments(folder, original):
    tags = defaultdict(set)
    for r in original:
        tags[r["panel"]].add(r["assembly"])
    records = {}
    for panel, name in (("cactus447", "main.json"), ("multiz470", "multiz470way.json"),
                        ("multiz100", "")):
        if name:
            blocks = [b["mafBlock"].split(";") for b in json.loads((folder / name).read_text())[panel+"way"]]
        else:
            text = (ROOT / "research/evolution/region.maf").read_text()
            blocks = [b.splitlines() for b in text.split("a score=")[1:]]
        for assembly, result in maf(blocks, tags[panel]):
            records[panel, assembly] = result
    epo = json.loads((ROOT / "extended.json").read_bytes())[0]["alignments"]
    human = epo[0]["seq"].upper()
    first, last = [j for j, a in enumerate(human) if a != "-"][128:258:129]
    for r in epo:
        name = r["species"]
        if name in tags["EPO"] and r["seq_region"] != "Y":
            records["EPO", name] = pair(human[first+1:last+1], r["seq"][first+1:last+1].upper())
    for r in original:
        k = (r["panel"], r["assembly"])
        dna, gaps = records[k]
        assert sha(dna.encode()) == r["A_sha256"], (k, len(dna))
        peptide(dna)
    assert len(records) == len(original)
    return records


def peptide(s):
    assert len(s) == 129 and set(s) <= set("ACGT") and CODE[s[126:]] == "*"
    p = "".join(CODE[s[j:j+3]] for j in range(0, 126, 3))
    assert p[0] == "M" and "*" not in p
    return p


def changes(a, b, step=1):
    return " ".join(f"{j//step+1}={b[j:j+step]}" for j in range(0, len(b), step)
                    if a[j:j+step] != b[j:j+step])


def restore(deltas):
    words = [REF[k:k+3] for k in range(0, 129, 3)]
    for obj in deltas.split():
        num, word = obj.split("=")
        words[int(num)-1] = word
    return "".join(words)


def broad_groups(folder, coverage):
    # Resolve a source tag only through the E073 assembly metadata.
    tags = [r for r in coverage if r["panel"] == "multiz470"]
    matches = re.findall(r"<tr><th>\d+</th>(.*?)</tr>", (folder/"cons470").read_text(), re.DOTALL)
    assert len(tags) == len(matches) == 470
    classes = {}
    for r, html in zip(tags, matches):
        fields = re.findall(r"<th[^>]*>(.*?)</th>", html)
        name = "_".join(fields[2].strip().split()[:2])
        name = {"Callithrix_pygmaea":"Cebuella_pygmaea", "Cebus_capucinus":"Cebus_imitator",
                "Microcebus_sp.":"Microcebus_jonahi"}.get(name, name)
        assert name == r["species"], (name, r["species"])
        group = fields[1].lower()
        if group == "cetartiodactyla":
            group = "artiodactyla"
        classes[name] = group
    classes.update({"Urocitellus_parryii":"glires", "Canis_lupus":"carnivora",
                    "Odobenus_rosmarus":"carnivora", "Orcinus_orca":"artiodactyla"})
    return classes


def readtree(text):
    # UCSC Newick input. Retain topology only.
    clean = re.sub(r":[0-9.eE+\-]+|\s+", "", text)
    tokens = iter(re.findall(r"[(),;]|[^(),;]+", clean))
    def node():
        t = next(tokens)
        if t != "(":
            assert t not in (",", ")", ";")
            return t
        children = [node()]
        while (sep := next(tokens)) != ")":
            assert sep == ",", sep
            children.append(node())
        return tuple(children)
    root = node()
    assert next(tokens) == ";"
    return root


def prune(tree, keep):
    if isinstance(tree, str):
        return tree if tree in keep else None
    out = tuple(k for child in tree if (k := prune(child, keep)) is not None)
    if not out:
        return None
    return out[0] if len(out) == 1 else out


def newick(tree):
    if isinstance(tree, str):
        return tree
    return "(" + ",".join(newick(c) for c in tree) + ")"


def leaves(tree):
    if isinstance(tree, str):
        yield tree
    else:
        for child in tree:
            yield from leaves(child)


def nominated(coverage):
    source = {r["assembly"]:r["species"] for r in coverage if r["panel"] == "multiz100"}
    return {source[k] for k in E098 if k in source}


def build(folder, output=HERE):
    inputs = verified(folder)
    original, selected, cov = [read(PANEL / (name+".csv")) for name in ("assemblies", "species", "coverage")]
    chosen = {(r["panel"], r["assembly"]) for r in selected}
    old = nominated(cov)
    groups = broad_groups(folder, cov)
    records = alignments(folder, original)
    out, tree_recs, seen = [], defaultdict(set), set()
    for r in sorted(original, key=lambda v: (v["panel"], v["assembly"])):
        sp, panel, tag = r["species"], r["panel"], r["assembly"]
        group = "primates" if r["group"] != "other_mammal" else groups[sp]
        dna, gaps = records[panel,tag]
        pep = peptide(dna)
        assert sha(dna.encode()) == r["A_sha256"]
        first = (panel,sp) not in seen
        seen.add((panel,sp))
        if panel in TREES and first:
            tree_recs[panel].add(tag)
        out.append((sp, group, panel, tag, int((panel,tag) in chosen), int(first),
                    int(sp in old), gaps, changes(REF,dna,3), changes(PROTEIN,pep)))
    write(output, "sources", "name sha256 source", inputs)
    write(output, "records", "species group panel tag chosen panel_first E098_or_human gap_cols triplet_changes aa_changes", out)
    for panel, file, n in [("cactus447", "tree", 447), ("multiz470", "tree470", 470)]:
        tree = readtree((folder / file).read_text())
        assert len(set(leaves(tree))) == n
        subset = prune(tree, tree_recs[panel])
        assert set(leaves(subset)) == tree_recs[panel], tree_recs[panel]-set(leaves(subset))
        (output / (panel+".nwk")).write_text(newick(subset) + ";\n")
    print("Verified", len(out), "mammalian records in", len(chosen), "species including human.")


if __name__ == "__main__":
    build(Path(sys.argv[1]))

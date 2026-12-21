"""Search public protein catalogs and examine the proposed upstream extension."""

import csv
import gzip
import hashlib
import itertools
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "rna-pairs"))
from fields import rc, sub

TARGETS = dict(r.split() for r in Path("targets.txt").read_text().splitlines())
A = TARGETS["A_full"]
LONG = TARGETS["extended_full"]
GTEX = "ALL_29834935.p2"
CODE = dict(
    zip(
        map("".join, itertools.product("TCAG", repeat=3)),
        "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        strict=True,
    )
)
ZEN = json.loads((ROOT / "research/peptide/zen.json").read_text())["files"]


def read(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def write(path, fields, rows):
    with open(path, "w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(fields.split())
        out.writerows(rows)


def sha(p, kind="sha256"):
    with p.open("rb") as f:
        return hashlib.file_digest(f, kind).hexdigest()


def verify(name, path):
    if name == "reviewed":
        assert (
            sha(path)
            == "4d15a4f2c5ed0eba1fa20b82ed4dcbcb7891510ff22bb874cbf51204311e1ece"
        )
        url = "https://rest.uniprot.org/uniprotkb/stream?format=fasta&compressed=true&query=proteome%3AUP000005640%20AND%20reviewed%3Atrue&includeIsoform=true"
    elif name == "hg38":
        assert sha(path, "md5") == "dcc3ea27079aa6dc3f9deccd7275e0f8"
        url = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.2bit"
    else:
        suf = {
            "GTEx": "fa.gz",
            "relaxed": "1MSrelaxedPep.fa.gz",
            "map": "protein_in_genome.gff3.gz",
        }[name]
        row = next(r for r in ZEN if r["key"] == "GTEx_StringTie_proteins_dedup." + suf)
        assert (
            path.stat().st_size == row["size"]
            and "md5:" + sha(path, "md5") == row["checksum"]
        )
        url = "https://zenodo.org/records/10417233/files/" + row["key"] + "?download=1"
    return name, url, path.stat().st_size, sha(path)


def digest(seq):
    return [x for x in re.split("(?<=[KR])(?!P)", seq) if x]


def normalize(seq):
    return seq.replace("I", "L")


def translated(s):
    assert len(s) % 3 == 0
    return "".join(CODE[s[i : i + 3]] for i in range(0, len(s), 3))


def near(start):
    return sum(p != q for p, q in zip("ATG", start, strict=True)) == 1


def models():
    # E056 records all A-containing human RNA structures in that comparison.
    for r in read(ROOT / "research/synthesis/starts.csv"):
        if r["start_offset_from_A"] != "0":
            continue
        n = int(r["bases_before_A"])
        first = int(r["first_base"])
        assert first - n == 2584154
        s = rc(sub(2584026, first))
        assert translated(s[n:]) == A + "*"
        triplets = {i: s[n + i : n + i + 3] for i in range(-3 * (n // 3), 0, 3)}
        prev = max((i for i, x in triplets.items() if CODE[x] == "*"), default=None)
        start = prev + 3 if prev is not None else min(triplets)
        visible = [x for i, x in triplets.items() if i >= start]
        ext = translated("".join(visible))
        yield [
            r["model"],
            r["label"],
            n,
            prev if prev is not None else "outside_model",
            len(visible),
            sum(x == "ATG" for x in visible),
            sum(near(x) for x in visible),
            triplets.get(-54, "outside_model"),
            ext,
            int(ext.endswith(LONG[: -len(A)])),
        ]


def tryptic(seq, fragment):
    # The whole fragment must have tryptic or protein boundaries at both ends.
    # There may be uncut sites within the query.
    parts = digest(seq)
    for i in range(len(parts)):
        target = ""
        for j in range(i, len(parts)):
            target += parts[j]
            if len(target) >= len(fragment):
                break
        if normalize(target) == normalize(fragment):
            return True
    return False


def boundaries():
    for name, seq in [("A", A), ("GTEx60", LONG)]:
        for key, x in TARGETS.items():
            if key in ("HBB", "H4"):
                continue
            idx = seq.find(x)
            yield [
                name,
                key,
                len(x),
                int(idx != -1),
                int(tryptic(seq, x)),
                len(digest(x)) - 1,
                int(idx == 0),
                int(seq.endswith(x)),
            ]


def fasta(path):
    with gzip.open(path, "rt") as f:
        name = None
        s = []
        for line in f:
            if line.startswith(">"):
                if name:
                    yield name, "".join(s).rstrip("*")
                name = line.split()[0][1:]
                s = []
            else:
                s.append(line.strip())
        if name:
            yield name, "".join(s).rstrip("*")


def search(name, path):
    stats = {k: [0] * 4 for k in TARGETS}
    items = [(k, q, normalize(q)) for k, q in TARGETS.items()]
    filter_words = tuple(sorted({word[:8] for k, q, word in items}))
    n = 0
    for acc, seq in fasta(path):
        n += 1
        s = normalize(seq)
        if not any(w in s for w in filter_words):
            continue
        for k, q, word in items:
            if word not in s:
                continue
            a = stats[k]
            a[0] += int(q in seq)
            a[1] += 1
            a[2] += int(tryptic(seq, q))
            a[3] += int(s == word)
            if name == "GTEx" and k == "extended_full":
                assert acc == GTEX and seq == LONG
    return [[name, n, k, *a] for k, a in stats.items()]


def extracted_features(path):
    # This single public catalog prediction has one exon and a neighboring untranslated part.
    features = []
    with gzip.open(path, "rb") as f:
        for line in f:
            if b"ALL_29834935.p2" not in line:
                continue
            chrom, source, kind, lo, hi, _, strand, phase, attrs = (
                line.decode().strip().split("\t")
            )
            keys = dict(a.split("=", 1) for a in attrs.strip(";").split(";"))
            if keys.get("Parent") != GTEX:
                continue
            assert (chrom, source, strand) == ("chrX", "transdecoder", "-")
            features.append([kind, chrom, strand, int(lo), int(hi), phase])
    return features


def check_extension(features):
    coords = {
        kind: (int(lo), int(hi)) for kind, chrom, strand, lo, hi, phase in features
    }
    assert len(coords) == 3
    lo, hi = coords["CDS"]
    exon_lo, exon_hi = coords["exon"]
    assert coords["three_prime_UTR"] == (exon_lo, lo - 1)
    s = rc(sub(lo, exon_hi))
    n = exon_hi - 2584154
    assert translated(s[n:]) == A + "*" and translated(s[exon_hi - hi :]) == LONG + "*"
    assert s[exon_hi - hi : exon_hi - hi + 3] == "CCG"
    assert hi - 2584154 == 54 and exon_hi - hi == 2
    assert s.index("ATG") == n == 56


def setup():
    write(
        "models.csv",
        "model chr bases_before_A previous_stop_A_offset in_frame_triplets ATG near_ATG minus54_triplet translated_extension contains_full_extension",
        models(),
    )
    write(
        "boundaries.csv",
        "model query length sequence_present tryptic_boundaries internal_cuts protein_start protein_end",
        boundaries(),
    )


if __name__ == "__main__":
    setup()
    w, p, g = map(Path, sys.argv[1:4])
    base = {"reviewed": p / "human.fasta.gz", "GTEx": p / "gtex.gz", "hg38": g}
    base.update(relaxed=w / "relaxed.gz", map=w / "loc.gz")
    write(
        "sources.csv",
        "source url bytes sha256",
        [verify(k, v) for k, v in base.items()],
    )
    features = extracted_features(base["map"])
    check_extension(features)
    write("mapping.csv", "feature chrom strand start1 end1 phase", features)
    counts = []
    for name, path in base.items():
        if name not in ("hg38", "map"):
            counts.extend(search(name, path))
    write(
        "catalogs.csv",
        "source records query exact_contains IL_contains IL_tryptic_boundaries IL_entire_entry",
        counts,
    )

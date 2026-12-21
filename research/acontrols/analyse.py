"""Build the short protein control tables. Run from this directory."""

import csv
import gzip
import hashlib
import io
import re
import struct
import subprocess
import sys
import zipfile
import zlib
from bisect import bisect_right
from collections import Counter, defaultdict
from pathlib import Path

A = "MQSLISPVTKAILVALFIFAILLILYVILWYICRDVDCDHGI"
regions = "AMY CBC DFC HIP MD STR V1C".split()
tissues = {
    "amygdala",
    "cerebellum",
    "cerebral cortex",
    "hippocampal formation",
    "basal ganglia",
}
files = {
    "short.tsv.gz": "https://rest.uniprot.org/uniprotkb/stream?format=tsv&compressed=true&fields=accession,gene_primary,length,protein_existence,ft_transmem,cc_subcellular_location,sequence&query=%28proteome%3AUP000005640%29%20AND%20%28reviewed%3Atrue%29%20AND%20%28length%3A%5B30%20TO%2090%5D%29",
    "human.fasta.gz": "https://rest.uniprot.org/uniprotkb/stream?format=fasta&compressed=true&query=proteome%3AUP000005640%20AND%20reviewed%3Atrue&includeIsoform=true",
    "gencode.fa.gz": "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_21/gencode.v21.pc_translations.fa.gz",
    "tissue.zip": "https://v25.proteinatlas.org/download/tsv/rna_tissue_consensus.tsv.zip",
}
url = "https://ftp.pride.ebi.ac.uk/pride/data/archive/2018/01/PXD005445/MaxQuant_Output.zip"


def get(path, url, start=None, n=None):
    if path.exists() and (n is None or path.stat().st_size == n):
        return
    args = ["curl", "-fsSL", "--max-time", "180", "--retry", "3", "--retry-all-errors"]
    if start is not None:
        args += ["--max-filesize", str(n), "-r", f"{start}-{start + n - 1}"]
    subprocess.run(args + [url, "-o", path], check=True)


def write(name, fields, rows):
    with open(name + ".csv", "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(fields.split())
        w.writerows(rows)


def key(s):
    return s.replace("I", "L")


def digest(s):
    return [p for p in re.split("(?<=[KR])(?!P)", s) if p]


def sha(x):
    return hashlib.sha256(x).hexdigest()


def retrieve(work):
    for name, link in files.items():
        get(work / name, link)
    start = 6219915124
    get(work / "tail.bin", url, start, 80000)
    with zipfile.ZipFile(work / "tail.bin") as z:
        member = z.getinfo("txt/peptides.txt")
    offset = member.header_offset + start
    assert offset == 6135985833 and member.compress_size == 51017052
    parts = []
    for i in range(0, member.compress_size + 1024, 4000000):
        p = work / f"chunk{i // 4000000}"
        n = min(4000000, member.compress_size + 1024 - i)
        get(p, url, offset + i, n)
        assert p.stat().st_size == n
        parts.append(p.read_bytes())
    data = b"".join(parts)
    pos = 30 + sum(struct.unpack("<HH", data[26:30]))
    assert data[30:46] == b"txt/peptides.txt"
    raw = zlib.decompress(data[pos : pos + member.compress_size], -15)
    assert len(raw) == member.file_size and zlib.crc32(raw) == member.CRC
    hashes = [
        [name, len((work / name).read_bytes()), sha((work / name).read_bytes()), link]
        for name, link in files.items()
    ]
    hashes.append(["txt/peptides.txt", len(raw), sha(raw), url])
    write("inputs", "source bytes sha256 url", hashes)
    return raw


def peptides(raw):
    stats = Counter()
    obs = {}
    fh = io.BytesIO(raw)
    h = next(fh).decode().strip().split("\t")
    ix = [h.index("Identification type " + name) for name in regions]
    rev, cont, spec = (
        h.index(c) for c in ["Reverse", "Potential contaminant", "MS/MS Count"]
    )
    for line in fh:
        r = line.rstrip(b"\r\n").split(b"\t")
        assert len(r) == len(h)
        stats["rows"] += 1
        if r[rev] or r[cont]:
            continue
        stats["clean"] += 1
        if int(r[spec]) < 2 or len(r[0]) < 7:
            continue
        stats["two_scans"] += 1
        pooled = [s for s, i in zip(regions, ix) if r[i] == b"By MS/MS"]
        if not pooled:
            continue
        stats["direct_before_check"] += 1
        if not r[h.index("Proteins")] or r[h.index("Leading razor protein")].startswith(
            b"REV__"
        ):
            continue
        stats["direct"] += 1
        obs.setdefault(key(r[0].decode()), set()).update(pooled)
    stats["unique_IL"] = len(obs)
    return obs, stats


def refs(path, gn):
    with gzip.open(path, "rt") as f:
        for row in f.read().lstrip(">").split("\n>"):
            title, *seq = row.strip().splitlines()
            label = (
                title.split("|")[2].split(".")[0]
                if gn
                else title.split("|")[1].split("-")[0]
            )
            yield label, "".join(seq).rstrip("*")


class Proteome:
    def __init__(self, pairs):
        self.index = []
        self.labels = []
        seq = []
        i = 0
        for title, s in pairs:
            self.index.append(i)
            i += len(s) + 1
            self.labels.append(title)
            seq.append(key(s))
        self.sequence = "|".join(seq)

    def owners(self, p):
        s = key(p)
        hits = set()
        j = self.sequence.find(s)
        while j >= 0:
            hits.add(self.labels[bisect_right(self.index, j) - 1])
            j = self.sequence.find(s, j + 1)
        return hits


def brain(work):
    values = defaultdict(dict)
    with zipfile.ZipFile(work / "tissue.zip") as z:
        fh = io.TextIOWrapper(z.open("rna_tissue_consensus.tsv"))
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["Tissue"] in tissues:
                values[r["Gene"]][r["Tissue"]] = float(r["nTPM"])
    assert all(set(v) in [tissues, {"cerebral cortex"}] for v in values.values())
    return {g: max(v.values()) for g, v in values.items() if set(v) == tissues}


def protein_rows(work, obs, stats):
    with gzip.open(work / "short.tsv.gz", "rt") as fh:
        data = list(csv.DictReader(fh, delimiter="\t"))
    stats["short_reviewed"] = len(data)
    data = [r for r in data if r["Protein existence"] == "Evidence at protein level"]
    stats["protein_evidence"] = len(data)
    gseq = list(refs(work / "gencode.fa.gz", True))
    useq = list(refs(work / "human.fasta.gz", False))
    stats["gencode_records"] = len(gseq)
    stats["uniprot_records"] = len(useq)
    gn = Proteome(gseq)
    un = Proteome(useq)
    full = defaultdict(set)
    for acc, s in gseq:
        full[s].add(acc)
    expr = brain(work)
    rows = []
    hits = []
    for r in data:
        acc, s, tm = r["Entry"], r["Sequence"], r["Transmembrane"].count("TRANSMEM")
        d = sorted(full[s])
        gene = d[0] if len(d) == 1 else ""
        loc = r["Subcellular location [CC]"].lower()
        soluble = int(
            tm == 0
            and "membrane" not in loc
            and any(v in loc for v in ("cytoplasm", "cytosol", "nucleus"))
        )
        n = expr.get(gene, "")
        fragments = set(digest(s))
        seq = key(s)
        potential = {
            seq[i:j]
            for i in range(len(s))
            for j in range(i + 7, len(s) + 1)
            if seq[i:j] in obs
        }
        valid = set()
        if gene:
            for p in sorted(potential):
                ug = gn.owners(p)
                up = un.owners(p)
                ok = ug == {gene} and up == {acc}
                hits.append(
                    [
                        acc,
                        p,
                        len(ug),
                        len(up),
                        int(ok),
                        len(obs[p]),
                        int(p in {key(x) for x in fragments}),
                    ]
                )
                if ok:
                    valid.add(p)
        recovered = sum(key(p) in valid for p in fragments)
        anchor = re.findall(r"TRANSMEM (\d+)\.\.(\d+)", r["Transmembrane"])
        core = any(
            max(0, min(int(b), i + len(p)) - max(int(a) - 1, i)) >= 7
            for a, b in anchor
            for p in valid
            for i in [seq.find(p)]
        )
        rows.append(
            [
                acc,
                r["Gene Names (primary)"],
                len(s),
                tm,
                soluble,
                len(d),
                gene,
                n,
                len(potential),
                len(valid),
                sum(len(p) >= 7 for p in fragments),
                recovered,
                int(core),
            ]
        )
    write(
        "controls",
        "entry gene length membrane_segments soluble_subset gencode_genes gene_id max_brain_ntpm observed_candidates specific_fragments digest_at_least7 digest_identified anchor_match",
        rows,
    )
    write(
        "matches",
        "entry sequence_IL gencode_genes uniprot_entries specific regions fully_tryptic",
        hits,
    )
    target = []
    for p in [A, *digest(A)]:
        target.append(
            [p, len(p), len(gn.owners(p)), len(un.owners(p)), len(obs.get(key(p), []))]
        )
    write(
        "target",
        "sequence length gencode_genes uniprot_entries observed_regions",
        target,
    )
    write("counts", "metric count", stats.items())


def summarize(rows):
    for filt in ("reference", "brain1", "brain10"):
        for lo, hi in ((30, 60), (61, 90)):
            for label, tm in [
                ("single", 1),
                ("no_segment", 0),
                ("soluble_subset", 0),
                ("multiple", 2),
            ]:
                selected = [
                    r
                    for r in rows
                    if lo <= int(r["length"]) <= hi
                    and int(r["membrane_segments"]) == tm
                    and r["gencode_genes"] == "1"
                    and (label != "soluble_subset" or r["soluble_subset"] == "1")
                    and (
                        filt == "reference"
                        or float(r["max_brain_ntpm"] or -1) >= int(filt[5:])
                    )
                ]

                def count(k, n=1, selected=selected):
                    return sum(int(r[k]) >= n for r in selected)

                yield [
                    filt,
                    lo,
                    hi,
                    label,
                    len(selected),
                    count("specific_fragments"),
                    count("specific_fragments", 2),
                    count("digest_at_least7"),
                    count("digest_identified"),
                    count("anchor_match"),
                ]


def read(name):
    with open(name + ".csv") as f:
        return list(csv.DictReader(f))


if __name__ == "__main__":
    work = Path(sys.argv[1])
    obs, stats = peptides(retrieve(work))
    print(stats, flush=True)
    protein_rows(work, obs, stats)
    write(
        "summary",
        "filter min_length max_length group n one_fragment two_fragments any_possible_digest any_detected_digest anchor_match",
        summarize(read("controls")),
    )

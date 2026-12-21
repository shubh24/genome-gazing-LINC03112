"""Check GRCh38 PhyloCSF candidate regions in the LINC03112 interval."""

import csv
import gzip
import hashlib
import subprocess
import sys
from pathlib import Path

URL = "https://data.broadinstitute.org/compbio1/PhyloCSF_Candidate_Coding_Regions/PCCRs.H_sapiens.hg38.GENCODE"
# One-based coordinates, in reading order. Exclude the final stop triplets.
RECIPES = {"A": (2584154, 42), "B": (2584260, 73)}


def compare(chrom, start, end, strand):
    hits = []
    for p, n in RECIPES.values():
        overlap = max(0, min(p, end) - max(p - 3 * n + 1, start) + 1)
        oriented = strand == "-" and (end - p) % 3 == 0
        hits.append((overlap, int(oriented and overlap > 0)))
    return [z for pair in hits for z in pair]


def main(root):
    with (
        open("regions.csv", "w", newline="") as regions,
        open("sources.csv", "w", newline="") as sources,
    ):
        a = csv.writer(regions, lineterminator="\n")
        b = csv.writer(sources, lineterminator="\n")
        a.writerow(
            ["gencode", "rank", "id", "chromosome", "start", "end", "strand", "score_per_codon", "codons", "A_bases", "A_frame", "B_bases", "B_frame"]
        )
        b.writerow(["gencode", "rows", "bytes", "sha256", "source"])
        for v in ["23", "27"]:
            url = URL + v + ".txt.gz"
            file = root / ("candidates" + v + ".gz")
            if not file.is_file():
                subprocess.run(
                    [
                        "curl",
                        "-fsSL",
                        "--retry",
                        "3",
                        "--max-time",
                        "180",
                        url,
                        "-o",
                        file,
                    ],
                    check=True,
                )
            with gzip.open(file, "rt") as stream:
                names = next(stream).rstrip().split("\t")
                for number, line in enumerate(stream, 1):
                    x = line.split("\t", 13)
                    chrom = x[4]
                    if chrom not in ("chrX", "chrY"):
                        continue
                    start, end = int(x[5]), int(x[6])
                    if start > 2584260 or end < 2584026:
                        continue
                    codons = int(x[names.index("NumCodons")])
                    assert end - start + 1 == 3 * codons
                    a.writerow(
                        [
                            v,
                            x[0],
                            x[1],
                            chrom,
                            start,
                            end,
                            x[7],
                            x[8],
                            codons,
                            *compare(chrom, start, end, x[7]),
                        ]
                    )
            b.writerow(
                [
                    v,
                    number,
                    file.stat().st_size,
                    hashlib.sha256(file.read_bytes()).hexdigest(),
                    url,
                ]
            )


if __name__ == "__main__":
    main(Path(sys.argv[1]))

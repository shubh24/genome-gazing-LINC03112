"""Check the bird and fish examples from E067 with the mammal rules. No model transfer."""

import hashlib
import json
import subprocess
import sys
from pathlib import Path

from integrate import HUMAN, code, rc, read, sub, write


def collect(inputs, work):
    for row in inputs:
        db, chrom = row["assembly"], row["chr"]
        if db not in ("danRer11", "galGal6"):
            continue
        assert row["strand"] == "+"
        left, right = int(row["first"]) - 458, int(row["last"])
        url = f"https://api.genome.ucsc.edu/getData/sequence?genome={db};chrom={chrom};start={left};end={right}"
        p = work / f"{db}_{chrom}_{left}_{right}.json"
        if not p.is_file():
            subprocess.run(
                ["curl", "-fsSL", "--max-time", "40", "--retry", "2", url, "-o", p],
                check=True,
            )
        seq = json.loads(p.read_text())["dna"].upper()
        assert len(seq) == 586
        assert hashlib.sha256(seq.encode()).hexdigest() == row["context_sha256"]
        yield (
            db,
            chrom,
            seq[447:464],
            seq[351:354],
            seq[457:],
            url,
            row["context_sha256"],
        )


def evaluate(records):
    human = rc(sub(2584026, 2584154))
    for db, chrom, window, triplet, dna, url, digest in records:
        assert len(dna) == 129 and dna[:3] == "ATG" and window[10:] == dna[:7]
        codons = [(dna[i : i + 3], human[i : i + 3]) for i in range(0, 126, 3)]
        changed = [(x, y) for x, y in codons if x != y]
        matched = sum(code[x] == code[y] for x, y in codons)
        assert code[dna[-3:]] == "*" and all(code[x] != "*" for x, _ in codons)
        yield [
            db,
            chrom,
            window,
            window[7],
            window[13],
            int(window == HUMAN[0]),
            triplet,
            len(changed),
            sum(code[x] == code[y] for x, y in changed),
            matched,
            dna[-3:],
            dna,
            digest,
            url,
        ]


if __name__ == "__main__":
    write(
        "birds_fish",
        "assembly chr A17 minus3 plus4 matches_A17 triplet_minus106 different_codons synonymous matching_amino_acids stop A_DNA context_sha256 url",
        list(evaluate(collect(read("../animalstarts/sequences"), Path(sys.argv[1])))),
    )

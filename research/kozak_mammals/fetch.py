"""Retrieve only UCSC data for the locus. Use a scratch directory outside Git."""

import subprocess
import time
from pathlib import Path

base = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/cactus447way/"
api = "https://api.genome.ucsc.edu/getData/"
paths = {
    "main.json": api
    + "track?genome=hg38;track=cactus447way;chrom=chrX;start=2583950;end=2584420",
    "tree": base + "hg38.447way.nh.txt",
    "stree": base + "hg38.447way.scientificNames.nh.txt",
    "multiz470way.json": api
    + "track?genome=hg38;track=multiz470way;chrom=chrX;start=2583950;end=2584420",
    "cons470": "https://raw.githubusercontent.com/ucscGenomeBrowser/kent/master/src/hg/makeDb/trackDb/human/hg38/cons470way.html",
}


def get(d):
    for file, url in paths.items():
        if not (d / file).is_file():
            subprocess.run(
                [
                    "curl",
                    "-fsSL",
                    "--retry",
                    "3",
                    "--max-time",
                    "45",
                    url,
                    "-o",
                    d / file,
                ],
                check=True,
            )
            time.sleep(0.1)


if __name__ == "__main__":
    import sys

    d = Path(sys.argv[1])
    d.mkdir(parents=True, exist_ok=True)
    get(d)

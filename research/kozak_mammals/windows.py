"""Retrieve small supplementary intervals. Respect NCBI's public rate limit."""

import csv
import re
import subprocess
import sys
import time
from pathlib import Path


def remote(row):
    chrom, pos = row["A_site"].split(":")
    pos = int(pos)
    tag = row["assembly"]
    if row["A_strand"] == "+":
        start, end = pos - 129, pos + 128
    else:
        start, end = pos - 128, pos + 129
    if not tag.startswith("HL") and tag not in ("lipVex1", "eulMac1"):
        return f"https://api.genome.ucsc.edu/getData/sequence?genome={tag};chrom={chrom};start={start - 1};end={end}"
    if tag == "eulMac1":
        chrom = chrom.removesuffix("v1")
    if tag == "HLrouAeg4" and chrom == "scaffold_m13_p_19":
        chrom = "JACASE010000019.1"
    if tag == "HLzalCal1" and chrom == "CM019819":
        chrom = "CM019819.1"
    if re.fullmatch(r"[A-Z]{2,6}[0-9]{6,}(\.[0-9]+)?", chrom):
        return f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={chrom}&seq_start={start}&seq_stop={end}&rettype=fasta&retmode=text"
    return ""


def retrieve(work):
    with Path("species.csv").open() as file:
        rows = list(csv.DictReader(file))
    for r in rows:
        if r["assembly"] == "cebCap1":
            continue  # Same genome as the EPO row
        if r["panel"] != "multiz470":
            continue
        tag = r["assembly"]
        url = remote(r)
        if not url:
            continue
        dest = work / (tag + ".seq")
        if dest.exists() and dest.stat().st_size:
            continue
        print(tag, flush=True)
        res = subprocess.run(
            ["curl", "-fsSL", "--max-time", "12", url], capture_output=True, check=False
        )
        if res.returncode == 0 and res.stdout:
            dest.write_bytes(res.stdout)
        else:
            print(tag, res.stderr[:180], flush=True)
        time.sleep(0.42)


if __name__ == "__main__":
    retrieve(Path(sys.argv[1]))

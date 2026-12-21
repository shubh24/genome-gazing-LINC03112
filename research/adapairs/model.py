"""Prepare the fixed coding set for E126. This step has no ribosome data."""
from __future__ import annotations
import csv
import gzip
import hashlib
from itertools import product
from pathlib import Path
import re
import sys
from collections import Counter,defaultdict

BASE=Path(__file__).resolve().parent
REF="GCF_015227675.2_mRatBN7.2"
URL="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/015/227/675/"+REF+"/"+REF+"_cds_from_genomic.fna.gz"
MD5="cf62f12cd7cdc7465d63bdec545e204f"
SHA="dc10ce51b04c2526c932134570a99622918c2da0e826ecc7e420d5b5a7d13371"
CODE=dict(zip(map("".join,product("TCAG",repeat=3)),"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))
def write(name,header,data,out=BASE):
    fields=header.split()
    with (out/(name+".csv")).open("w",newline="") as f:
        x=csv.writer(f,lineterminator="\n")
        x.writerow(fields)
        for row in data:
            assert len(row)==len(fields),(name,row)
            x.writerow(row)
def read(name):
    with (BASE/(name+".csv")).open() as f: return list(csv.DictReader(f))
def each(p):
    with gzip.open(p,'rt') as f:
        name=None
        for line in f:
            if line.startswith(">"):
                if name: yield name,"".join(seq)
                name=line.rstrip()
                seq=[]
            else: seq.append(line.strip().upper())
        if name:yield name,"".join(seq)

def curated(chrom,acc,seq,header):
    if not acc.startswith("NP_"):return "not_NP"
    if not chrom.startswith("NC_") or chrom=="NC_001665.2":return "not_nuclear_chromosome"
    if "[partial=" in header:return "partial"
    if len(seq)<3*76:return "short"
    if len(seq)%3 or seq[:3]!="ATG" or seq[-3:] not in {"TAA","TAG","TGA"}:return "start_stop_length"
    if set(seq)-set("ACGT"):return "other_base"
    if any(seq[j:j+3] in {"TAA","TGA","TAG"} for j in range(0,len(seq)-3,3)):return "internal_stop"
    return "suitable"

def run(work):
    p=work/"cds.fna.gz"
    assert hashlib.md5(p.read_bytes()).hexdigest()==MD5
    assert hashlib.sha256(p.read_bytes()).hexdigest()==SHA
    records=[]
    genes=defaultdict(list)
    reasons=Counter()
    for index,(header,dna) in enumerate(each(p)):
        chrom=header[5:].split('_cds_')[0]
        acc=(re.findall(r"\[protein_id=([^\]]+)\]",header) or ["-"])[0]
        gene=int((re.findall(r"GeneID:(\d+)",header) or ["0"])[0])
        status=curated(chrom,acc,dna,header)
        if status=="suitable" and not gene: status="no_GeneID"
        reasons[status]+=1
        if status=="suitable":genes[gene].append((-len(dna),acc,index))
        records.append((gene,acc,chrom,dna))
    chosen={min(candidates)[2] for candidates in genes.values()}
    with (work/"genes.tsv").open("w") as first,(work/"others.tsv").open("w") as rest:
        for i,record in enumerate(records):
            dest=first if i in chosen else rest
            print(*record,sep="\t",file=dest)
    print(len(records),len(chosen),sum(len(records[i][3]) for i in chosen))
    write("selection","stage category n",[
        ["all","coding_records",len(records)],
        *[["filter",k,n] for k,n in sorted(reasons.items())],
        ["selected","one_per_gene",len(chosen)],
        ["selected","bases",sum(len(records[i][3]) for i in chosen)],
        ["selected","chromosomes",len({records[i][2] for i in chosen})]])
    print(reasons)

if __name__=="__main__":run(Path(sys.argv[1]))

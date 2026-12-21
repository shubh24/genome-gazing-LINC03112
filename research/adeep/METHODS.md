# Reproduce the jawless fish comparison

Use Python 3.11 or later, a C++17 compiler on a little-endian machine, and curl. The offline command is `python3 check.py` from this directory. A complete new run downloads about 2.4 GB. Our run reused the 835 MB GRCh38 file from [E058](../initiation/METHODS.md) and the reviewed human proteins from [E040](../peptide/report.md), so the new inputs required about 1.55 GB.

```sh
set -e
w=$(mktemp -d)
python3 fetch.py "$w"
curl -fsSL 'https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.2bit' -o "$w/human.2bit"
curl -fsSL 'https://rest.uniprot.org/uniprotkb/stream?format=fasta&compressed=true&query=proteome%3AUP000005640%20AND%20reviewed%3Atrue&includeIsoform=true' -o "$w/human.fa.gz"
clang++ -O3 -std=c++17 scan.cpp -o "$w/scan"
for x in lamp hag human
do
  "$w/scan" "$x" "$w/$x.2bit" > "$w/$x.hist" 2> "$w/$x.best"
done
python3 sites.py "$w"
python3 local.py "$w" "$w/human.2bit" "$w/human.fa.gz"
python3 check.py
```

## Sources

[fetch.py](fetch.py) verifies the UCSC MD5 values of DNA and gene maps. [sources.csv](sources.csv) lists file sizes, checksums and URLs. Compare the human source hashes against [E083](../aidentity/sources.csv) because live releases can change. Human A comes from the reverse strand on GRCh38 chrX. The fish references come from [GenArk](https://hgdownload.soe.ucsc.edu/hubs/vertebrate/index.html).

- Sea lamprey, *Petromyzon marinus*, [GCF_048934315.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_048934315.1/), UKy_Petmar_22M1.pri1.0. The RefSeq map carries the date 19 August 2025.
- Atlantic hagfish, *Myxine glutinosa*, [GCF_040869285.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_040869285.1/), UKY_Mglu_1.0. The RefSeq map carries the date 9 June 2025.
- [Pond’s article](https://spond.github.io/CV.js/blog/2026-12-18-linc03112-microprotein-conjecture-25.html) motivated this comparison. The three earlier sites from E099 are controls, not jawless fish.

## Procedure

1. [scan.cpp](scan.cpp) reads packed DNA as in E083. Exclude the mitochondrial records chrM, NC_001626.1 and NC_002639.1. Keep lower-case sequence. Break at unknown bases and stop instructions. Read all three groups of three on each strand with the standard nuclear genetic code. Count exact amino acid matches to A for every uninterrupted 42-residue window. Score methionine only for ATG. Also count the subset beginning with ATG and followed immediately by a stop. No gaps or changes of frame are allowed.
2. Use the E067 threshold of at least 32 identities to retain [all matches](hits.csv). Those coordinates span 126 coding bases. This threshold selects candidates. It is not a statistical test. After seeing CAC at the first aligned position on chromosome 61, inspect the preceding triplet. Count its extra ATG separately. The extended 43-residue candidate does not qualify for the original 42-residue start and stop count.
3. [sites.py](sites.py) reads the same reference bases again with a Python decoder. Confirm primary chromosomes against assembly reports. Fetch each 129-letter interval directly using NCBI EFetch with strand 1 or 2. Verify every oriented base. Repeat for the 132-letter interval on chromosome 61. Use +1 for the first A of ATG in the 17-letter context. Measure the B triplet from the aligned position and the proposed start separately. The E099 controls put each 129-letter coding sequence between short flanks on each strand in a temporary 2bit record. All [six controls](controls.csv) recovered the correct score, strand and sequence.
4. For each candidate list transcripts in the 100,000 bases on either side and all overlapping exons in [nearby.csv](nearby.csv). Check eight selected local RNA predictions from NCBI for the complete aligned DNA. A blank means the transcript was not in the eight. Zero means it was checked but did not match. The translocase predictions are [XM_032956692.2](https://www.ncbi.nlm.nih.gov/nuccore/XM_032956692.2) and [XM_068132771.1](https://www.ncbi.nlm.nih.gov/nuccore/XM_068132771.1). They do not establish a relationship with A.
5. [local.py](local.py) uses reviewed human [DHRSX Q8N5I4](https://www.uniprot.org/uniprotkb/Q8N5I4/entry) as a marker. It counts exact contiguous seven-residue matches in all six translated frames within 400,000 bases either side of the 126 bases. Human X gave 288 matches. This verifies the code on the same species only. The hagfish window contains 1,000 unknown bases. The test is insensitive to substitutions and exon breaks. A negative cannot establish gene loss.
6. The offline check confirms the saved counts, translations, sequence hashes and controls. It does not rerun the genome search or contact public services.

# E127 · Mouse ribosome data and methods

[Question and plan](PLAN.md) · [Report](README.md) · [Run list](runs.tsv)

## Inputs

We used the three resting Pan input libraries in [GSE213023](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE213023). The [study](https://pmc.ncbi.nlm.nih.gov/articles/PMC11088998/) measured primary mouse cortical neurons. We took the input fraction, before selection for nearby labelled proteins. The [GEO sample record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6568762) specifies cycloheximide treatment. Resting describes the study group. This differs from untreated rat cultures and from tissue from the hippocampus. Do not count runs as separate animals. No protein measurement enters this analysis.

We took the [run table](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA878797&result=read_run&fields=run_accession,sample_alias,experiment_title,read_count,base_count,fastq_bytes,fastq_md5,fastq_ftp&format=tsv) from the European Nucleotide Archive. We selected titles containing REST_Pan_in. We verified each compressed file against the ENA size and MD5 checksum. We checked total reads and bases independently.

We used the [C57BL/6J chromosome 7 reference](https://www.ncbi.nlm.nih.gov/nuccore/OZ077248.1?from=489541&to=497540) retained in [E067](../animalstarts/intervals.csv). The 129 letters start at one-based position 492541. We checked the SHA-256 of the 8,000-letter window. Mouse positions 35–37 are GAC GTG GAC. The corresponding rat and human triplets are in [E122](../arattarget/codons.csv). The direct lookup avoids relying on an alignment to a different reference. The authors used mm10. Our control reference was mm39.

## Commands

Run in this directory in a clean checkout. The calculation rewrites the CSV files. Use Python 3.11 or later, curl, zlib and a C11 compiler. We used Python 3.13. Keep the compressed data and the compiled program in a temporary folder. Allow 5 GB of scratch space. The fetcher can resume its own incomplete ranges. The original run reused a local mm39.2bit file.

```sh
w=$(mktemp -d)
curl -fSL https://hgdownload.soe.ucsc.edu/goldenPath/mm39/bigZips/mm39.2bit -o "$w/mm39.2bit"
curl -fSL https://hgdownload.soe.ucsc.edu/goldenPath/mm39/database/ncbiRefSeq.txt.gz -o "$w/mm.tsv.gz"
python3 fetch.py "$w" 6
python3 reference.py "$w" "$w/mm39.2bit"
cc -O3 -Wall -std=c11 screen.c -lz -o "$w/screen"
for run in SRR21503376 SRR21503369 SRR21503384
do
    "$w/screen" "$w/ref.txt" "$w/$run.fastq.gz" > "$w/$run.log"
done
python3 analyse.py "$w"
python3 bounds.py
python3 check.py
```

The SHA-256 of the genome is `40b4c36f83e761a40ba6d1b5357435ae56dd4df4db6cbafd7f5b1a4c85c2e360`. The compressed gene table had SHA-256 `6ee9230280a3f9f0c4f4a9be718bcfff840053cb1ef54656bb1f29e532632017`. An updated gene table can change the set of controls. The file reader checks the four possible byte alignments in the packed genome, on both strands. It does not apply the mask for unknown bases. A missing exact copy in this reference is insufficient evidence for a biological loss.

## Counts and position tests

1. [Select controls](reference.py) from the complete NM_ records on mm39 chromosomes 1–4. Require a standard start and stop, at least 300 coding bases, length divisible by three and at least 75 preceding bases. Keep the longest coding sequence per gene name. Use the alphabetically last accession to break ties. Order the names alphabetically. Take the 75 letters before the start and the first 210 coding letters. Separate the even and odd gene indices, starting at zero.
2. [Scan each read](screen.c) for any 21 consecutive letters of the 129-letter mouse interval on either strand. Use the first such match as a candidate. Test the entire fragment at that position against the larger window. Count only exact forward matches with at least 21 letters of overlap. This can miss sequence variants and splice junctions. It cannot certify a unique origin. The reverse check counts initial candidates only.
3. Separately search controls using letters 5–25 of reads 25–45 letters long. Require a single match within all control windows. This is a calibration panel. We did not align to the whole genome. Record agreement at both ends before requiring a full match. The last part of the read did not behave like the start. [The plan](PLAN.md) gives the timing of the additional test that removed the last five letters. Count control hits with exact agreement across the remaining sequence. Exclude clipped reads shorter than 25 letters from calibration. Keep shorter inserts in the separate upper counts.
4. [Estimate the position](analyse.py) for each length in each run. Count each control site once per length. Among even indices, select the largest start peak at 10–20 letters before the first coding letter. Break ties toward shorter distances. Require 100 sites within 30 letters of the start and a peak at least 1.4 times the second largest. Use odd indices to check positions 60–149 after the start. Require at least 100 sites and at least half in the expected grouping of three. Apply the estimate to the fragment start. A P site holds the growing chain. The A site receives the next amino acid, one codon later.
5. Calculate codon counts for all accepted lengths and separately for all lengths with any positive start peak in the tested interval. The latter rows use the label `unfiltered` and cannot establish positions. Check shifts of −3, −1, +1 and +3 bases. Count all reads, different full sequences and different start and length pairs separately. A zero when no length qualifies represents no usable positions.
6. [Compute upper counts](bounds.py) allowing any offset from 10 through 20 letters for each exact trimmed insert. For example, a start at +82 through +94 could reach one of the three letters at +102 through +104. This test even allows a different offset for each insert. It cannot establish a pause. Sparse signals in the selected interval and imperfect calibration limit rat–mouse comparisons.

[Genome lookup](reference.csv) · [Control ends](ends.csv) · [Calibration](calibration.csv) · [Overlap counts](matches.csv) · [Positions](positions.csv) · [Sensitivity to shifts](sensitivity.csv) · [Bounds](bounds.csv)

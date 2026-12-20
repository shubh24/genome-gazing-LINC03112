# LINC03112 reading frames in human cells

## Can the combined result hide a difference?

Yes. The published totals do not establish a difference. [Anthropic’s report](https://conjectures.claude.com/genome-gazing/25) assigns 47 of 124 footprints to the proposed frame A and 52 to the overlapping frame B. The remaining 25 fall in the third frame. These are measurements of RNA fragments. They do not count people, cells, or completed peptides.

At most 49 of the 71 studies could have contributed two or more A or B observations each. Thus at least 22 studies had at most one such observation. At most 9 studies could have contributed 10 or more. The actual distribution is unknown. Multiple studies can use the same cell line.

For example, splitting A and B into two groups of (23, 26) and (24, 26) gives almost the same proportions. Splitting them into (45, 4) and (2, 48) gives opposite preferences. Both examples preserve the same group sizes and totals. These are hypothetical counts. Neither pattern is an observation.

## Which information is public?

The report says the authors calculated totals for each dataset and treatment. Its public figure shows only the combined human comparison. I found no list linking each of the 71 studies to those counts in the [catalog record](https://conjectures.claude.com/data/c/25/v4/page.json) or [technical paper](https://assets.claude.com/2f8597c2309bb90e3d0ff585508583bc4a045f3b.pdf). The authors used codons 2 through 34 for this comparison. It cannot test codon 35.

The six accessions below are separate inputs named in the report. Their overlap with the 71 studies is unknown. I screened the sample titles in 206 European Nucleotide Archive records for ribosome profiling labels. This identified 83 candidate runs. The run counts are not frame counts. Blank fields in human_runs.csv indicate unknown values.

| Archive study | Cell line in the report | Candidate runs |
|---|---|---:|
| [SRP048825](https://www.ebi.ac.uk/ena/browser/view/SRP048825) | H1 | 23 |
| [SRP071232](https://www.ebi.ac.uk/ena/browser/view/SRP071232) | SA001 | 12 |
| [SRP071235](https://www.ebi.ac.uk/ena/browser/view/SRP071235) | SA001 | 24 |
| [SRP109126](https://www.ebi.ac.uk/ena/browser/view/SRP109126) | WIBR3 | 6 |
| [SRP328685](https://www.ebi.ac.uk/ena/browser/view/SRP328685) | H9 | 12 |
| [SRP524765](https://www.ebi.ac.uk/ena/browser/view/SRP524765) | H1 | 6 |

## Best comparison for cell type

[GSE100007](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE100007) has two ribosome profiling runs each for embryonic stem cells, neural precursor cells, and day 14 neurons. This allows a comparison across stages in one cell line. [The archive record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2667787) describes transcript abundance tables for annotated protein-coding genes. They lack individual ribosome positions. The six raw files total about 40.5 GB compressed. I did not analyze these six raw files.

A study of differences between people needs several donors measured in the same cell type and under comparable conditions. A sample accession or replicate number does not identify a donor. Even a difference between the two frames could reflect the time ribosomes spend at a position. Check whether a result depends on a single position or study.

## Missing data request

Could you share the 71 study accessions for LINC03112 and the counts in all three reading frames for codons 2–34, including zero counts? Please include the run, cell type, cell line, treatment, replicate, and anonymized donor code where available. Please identify any studies that share samples. Per-position counts and the rules used to assign ribosome positions would allow an independent check.

## Rat file

SRR9596299 matched the archive checksum and read count. The 73 candidate records in the earlier partial scan agree with the corresponding portion of the full file. The full scan identified 124 candidate matches, including 91 distinct read sequences. Of 7 assumed offsets, only offset 14 placed the highest count of distinct reads at codon 35 within codons 27–41. This is a sensitivity check. The offsets are not calibrated. The 124 rat matches and the 124 published human footprints are unrelated.

Run index.py in the human71 directory to regenerate the metadata index. Run verify.py in fullrat to check the count tables. The fullrat audit script reads completed rat files in Downloads and requires Python 3.11 or later, a C compiler and zlib.

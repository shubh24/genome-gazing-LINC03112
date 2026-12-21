# E121 · Reproduction and limits

[Result](README.md) · [Plan and later changes](PLAN.md) · [Earlier sample and genome checks](../afishreading/METHODS.md)

## Input

We used the same [day 5 sample GSM1131537](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1131537) as E116. The GEO series is [GSE46512](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE46512). The authors describe their original processing in [Chew and colleagues](https://pmc.ncbi.nlm.nih.gov/articles/PMC3678345/). E116 used a published summary. We used the original SRA reads. The unit of observation is one record in a single sequencing library. We cannot estimate variation between fish.

| Input | Integrity check |
|---|---|
| [Public SRA archive SRR836199](https://sra-pub-run-odp.s3.amazonaws.com/sra/SRR836199/SRR836199) | 3,725,212,992 bytes. [NCBI MD5](https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve?acc=SRR836199) `2788d1489b13d5bab321bac4ece79970` |
| [ENA run count](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=SRP021915&result=read_run&fields=run_accession%2Csample_title%2Cread_count&format=tsv) | SRR836199, 121,349,883 reads |
| Zebrafish Zv9 reference | UCSC danRer7.2bit and refGene.txt.gz. [E116 URLs and SHA-256](../afishreading/sources.csv) |
| Target coordinates | [E116](../afishreading/coordinates.csv) on Zv9. The A start has offset zero. E067 and E116 verify both copies. |

## Reproduce

From a clean checkout, change to `research/afishraw`. Use Python 3.11 or later, cc with C99, curl and NCBI [SRA Toolkit](https://github.com/ncbi/sra-tools) vdb-dump on PATH. We used Python 3.13.5 and vdb-dump 3.4.1. The offline check needs only the repository and Python. The complete run uses temporary files and writes new copies of the result tables here. Use a new absolute temporary path. The download script checks for 5 GB of free space. This study used about 4.1 GB for downloads.

```sh
python3 check.py
w=$(mktemp -d)
vdb-dump --version
sh reproduce.sh "$w"
```

[Download](fetch.py) · [Reproduction script](reproduce.sh) · [Reference intervals](reference.py) · [Adapter check](adapter.py) · [Full scan](extract.py) · [Prefix filter](filter.c) · [Scoring](score.py) · [Additional counts](followup.py) · [Pair selection](pairref.py) · [Unique positions](uniqueness.py) · [Pair comparison](paired.py)

## What we counted

1. **Reference.** Select the first complete NM accession in alphabetical order per gene symbol from the forward strand on numbered chromosomes. Require a coding length divisible by three. Hold out *dhrsx*. Use its spliced NM_001256719 sequence and the two unspliced intervals surrounding A. Compare their DNA to the E067 checksums. Use the same first exons as E116 for grouping. Restrict known ends to the final coding exons with continuous flanks through 24 bases after the stop. Reject intervals with unknown bases and skip overlaps as in E116. Use even chromosomes for training and odd chromosomes for validation. [Selected regions](regions.csv)
2. **Added sequence.** A short sequence called an adapter follows the protected RNA insert. The proposed rule used the most common 12-letter word beginning after 27 to 32 letters in the first 100,000 reads. The result was CGGGACCGGGGC, with 18,429 occurrences but only 80 different prefixes. The strongest words overlapped, consistent with repeated internal sequence. The rule failed. Counting each different 44-letter record once left 13,954 sequences. The leading word then became CTGTAGGCACCA, with 382 occurrences after 359 different prefixes. Use the latter for the corrected screen. We made this change before examining A. Both summaries remain available. The 100,000 reads also enter the main screen. [Modes by position](adapter.csv) · [Both rules](adapter_modes.csv)
3. **Prefix filter.** Stream the archive with `vdb-dump -C READ -f tab`. Index 27-letter prefixes. Include all single substitutions for the two A targets during filtering only. Skip shorter or ambiguous prefixes. Count simultaneous hits to multiple positions within each class and exclude them from that class. The three classes are coding interiors, known ends and targets. One record can contribute to a control interior and end. The two target starts −270 through +169 include flanks. E116 showed that the prefixes spanning A have unique locations in the unspliced genome within one difference. We cannot detect every alignment across a splice. [Scan](scan.csv)
4. **Insert length.** Require the earliest exact match of the first five adapter letters after 27 through 32 letters. Require the entire insert to match its reference. Require a 12-letter adapter match in a stricter screen. In a separate relaxed screen, permit one substitution in the first eight letters of the adapter and one in the insert. The relaxed screen adds one read on chromosome 1 at +78. A separate check considered lengths outside the interval with eight matching adapter letters. We only consider records that passed the 27-letter filter. We cannot estimate general coverage outside this length range. We made no base quality correction or claim about variants. [Exclusions](steps.csv) · [Insert counts](inserts.csv)
5. **Repetition.** Count identical inserts and full read sequences separately. Distinct sites, distinct insert lengths at a site and total read records have different meanings. The 27- and 30-letter inserts at +112 have the same exact first 27 reference letters. At the two peaks we cannot distinguish repeated copies from separate ribosomes. [Repetition among controls](multiplicity.csv)
6. **Published positions.** For 27–28, 29–31 and 32 letters, the authors list 12, 13 and 14 respectively as P-site positions. Counting the first letter as position one means adding 11, 12 and 13 to the genomic start of the read. This convention reproduces all 38 units in E116. Treating the same numbers as zero-based increments reproduces no exact site counts at A and only one at *dhrsx*. The first convention recovers the exact count at 27 of 34 *dhrsx* positions. We did not try to reproduce the original whole-transcriptome aligner or all adapter corrections. [Agreement](overlap.csv) · [Individual comparisons](positions.csv)
7. **Grouping.** Keep interior P-site estimates from 30 through length minus 31 relative to the first coding exon. For each length, test the published ordinal offset and the two neighbouring choices. Count the distinct occupied positions and total records in the expected grouping. For each length require at least 100 positions, at least half the positions and half the records with the same offset in training and validation. No class passed. For a passing length, require its strongest end signal in that grouping three bases before the stop in both measures and partitions. We kept P-site estimates from −24 to +6 relative to each stop. The table also shows the raw start with the largest number of occupied genes and read records regardless of grouping. [Calibration](calibration.csv) · [End positions](control_ends.csv) · [Decisions](decisions.csv)
8. **Original screen.** A pass requires at least six positions in the expected grouping, with each third represented, and more than half of both occupied positions and reads in that grouping. Show positions under the published rule and after calibration. Zero calibrated observations reflect the failed controls. No threshold was lowered. [Screen](screen.csv)

## Matched comparison after observing the two read lengths

Begin with [E116's 2,016 genes](../afishreading/end_pairs.csv). Require a full coding exon with an extra 15 letters before the paired windows and an uninterrupted sequence through 24 letters beyond the stop. This leaves 1,522 genes. Run the exact filter again with just these control windows. [Second scan](pair_scan.csv)

Assign positions using the ordinal offsets above. The final window covers −126 through −1 relative to a real stop. The preceding window covers −252 through −127. Its artificial endpoint is at −126. Use each window's own endpoint to compare occupied positions three and two letters before it. We also recorded whether a single raw start accounted for all signal at those positions. A stricter check requires exactly 27- and 30-letter inserts from −14 and no other insert at the two positions. The half-signal rule uses read records as weights. It cannot correct for amplification.

[Paired windows](paired.csv) and [component counts](paired_endpoints.csv) report the underlying observations. In [summaries](paired_totals.csv), both windows must meet any stated signal and position limits. The [mapping comparison](paired_mapping.csv) uses the E116 27-letter search on both DNA strands. It checks prefixes at −14 for both endpoints, including up to one substitution. It does not verify all competing read starts. Both windows were unique by this definition in 1,340 genes. The controls come from the same sample. They can help interpret a footprint pattern, but cannot estimate the chance of translation or peptide release.

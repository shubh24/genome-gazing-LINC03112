# KDM2B and the 129 bases in mouse RNA

## Result

The mouse RNA still contains the 129 bases after loss of the KDM2B CxxC domain. The strongest evidence comes from the two mutant neurosphere libraries. We found no reads across either junction that includes Kdm2b exon 13. In the same two libraries, 23 and 35 read pairs contained all 129 target bases in one read. Of these pairs, 10 and 18 also matched the first splice junction of the target RNA.

| Source | Kdm2b exon 13 included | Kdm2b exon 13 skipped | Target rate per 100 million | Entire target and first join |
|---|---:|---:|---:|---:|
| Hippocampus | 608 → 118 | 6 → 119 | 542 → 493 | 32 → 34 |
| Neurospheres | 286 → 0 | 3 → 34 | 851 → 968 | 27 → 28 |
| Cortex | 762 → 64 | 2 → 122 | 552 → 569 | 19 → 12 |

Each arrow runs from control to mutant. The rate is the mean of the individual library rates for A30. The other columns give raw pair counts. Library sizes differ. See the [shared summary](../gse222464/summary.csv) for the other rates.

The three comparisons do not show a consistent increase. In hippocampus, one mutant library had a higher rate than all controls. The other two had lower rates than all controls. In neurospheres and cortex, both mutant rates were within the corresponding control range. The small groups limit the conclusions. The data cannot rule out a change in a specific cell type. The reads cannot tell us whether the cells made a peptide.

## Study design

We used the Kdm2b samples from [GSE222464](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE222464). The [study](https://pmc.ncbi.nlm.nih.gov/articles/PMC10576813/) removed exon 13 of Kdm2b in cells of the Emx1 lineage. This exon codes for the CxxC domain. This part of KDM2B helps it bind to chromatin. The mice can still make shorter KDM2B proteins. The control group includes mice that carry one or two copies of the conditional allele.

The 129 bases of interest are at a different location. We looked for changes in the amount of RNA that contains this sequence. A change can result from direct regulation, other changes in the cells, or a change in cell types.

| Source at birth | Control libraries | Mutant libraries | Control pairs | Mutant pairs |
|---|---:|---:|---:|---:|
| Hippocampus | 3 | 3 | 68,262,588 | 68,260,992 |
| Neurospheres | 2 | 2 | 54,107,458 | 42,603,228 |
| Cortex | 2 | 2 | 57,466,950 | 50,234,027 |

The researchers grew neurospheres from hippocampal progenitor cells. These cultures differ from intact tissue. Each library contains pairs of 150-base reads. See [GEO records for each sample](samples.csv) and [archive sizes and checksums](manifest.csv). The replicate numbers do not establish a match between a control mouse and a mutant mouse.

## Checks on the intervention

We tested the Kdm2b RNA in each library. The first two joins in [junctions.csv](junctions.csv) show that the RNA includes exon 13. The third join connects exon 12 directly to exon 14. Each count requires 15 exact bases on each side of the join in one read. Each pair counts once per join. The last column counts each pair once if it supports one or both inclusion joins.

Exons 12, 13 and 14 are on the reverse strand of mouse chromosome 5. For [NM_001003953 in UCSC refGene](https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/refGene.txt.gz), the mm10 intervals are [122921384, 122921471), [122888529, 122888754) and [122883318, 122883462). Coordinates start at zero. Each end coordinate is excluded. The uppercase [UCSC DNA sequence](https://api.genome.ucsc.edu/getData/sequence?genome=mm10;chrom=chr5;start=122883318;end=122921471) has SHA-256 digest `fafa481a339bc93a9d8d62811a3430f106d01616414db22716ecec11c4172913`. Counts differ between junctions because the local sequences and the number of possible starts differ. These counts do not give the fraction of cells with the deletion.

The [published expression tables](tables.csv) provide an additional check. We calculated the mean FPKM in each group and divided the mutant mean by the control mean. The [results](controls.csv) agree with the reported increase in Wnt pathway activity. In hippocampus, Lef1 rose to 2.54 times the control mean. Sfrp2 rose to 2.42 times the control mean. In neurospheres, the corresponding ratios were 5.53 and 2.38. In hippocampus, the progenitor markers Pax6 and Neurog2 rose to 1.93 and 2.86 times control levels. Changes in cell composition could affect the RNA signal.

The published tables use the mm10 reference. We did not find a row named Linc03112 in these tables. This cannot show that the RNA was absent. We searched the original reads with a newer [mouse chromosome 7 sequence](https://www.ncbi.nlm.nih.gov/nuccore/OZ077248.1?from=489541&to=497540).

## Checks on the target

All 14 archive sizes and checksums passed. Each scan read 340,935,243 pairs. In each library, at least 48 pairs covered each of the 129 bases. We found matches in both read orientations in all libraries. One pair in SRR23025030 gave conflicting orientations. We counted it once.

Across these 14 libraries, 1,504 pairs matched the main first join with at least 21 exact bases on each side. Of those pairs, 1,243 also contained at least 30 target bases. We also detected 87 pairs across similar joins from three later donor sites. The last bases before the gaps were 492766, 492818 and 492870. None of those 87 pairs also matched 30 target bases. These donors lie farther from the target. A short RNA fragment could miss it even if the complete RNA contains it.

We found no local join that cut out any part of the 129 bases under the rules below. An RNA that starts after the target can omit it without such a join. These observations cannot give the percentage of RNA molecules that contain the target.

### Counting rules

The 129 bases are at positions 492541 to 492669 of OZ077248.1. We used the [shared count method](../gse222464/count.py). A30 means that one read matches at least 30 consecutive bases in the target. We checked both orientations. A pair counts once at each position that its exact matches cover. [Depth](depth.csv) gives counts at each position from 1 to 129. [Support](support.csv) gives the minimum, median and maximum depth. It also gives the median for each third of the target.

FR means that read 1 matches the reference direction or read 2 matches the reverse direction. RF means the opposite orientation. A pair with evidence for both goes in the ambiguous column. The direction of a read alone cannot identify the strand of the original RNA.

The shared A_join count uses 12 bases on each side of a join. The sequence at position 493317 starts with the same 12 bases as the sequence at position 493011. Base 13 differs. Use A_join only as evidence for a link to a later section of the RNA. The intron contains repeated sequences. Its count cannot identify the source of all matches.

We also searched for other RNA joins in the 8,000-base reference window. We required at least 21 exact bases on each side in the same read. For repeated sequences, we extended the match until it had one location in the window. For example, the 21 bases that end at 492818 also occur at three other donor sites. We required 29 bases to identify 492818. Each side must occur once in the window and contain at least three different bases. The gap must contain at least 20 bases. It must start with GT and end with AG in the reference direction. We excluded continuous matches to the reference. This test can miss other joins, including those outside the window and joins on the opposite strand.

[Local joins](local_joins.csv) gives the coordinates of the last base before each gap and the first base after it. The table includes zeros for all six joins from the [previous mouse data](../mouse/mouse_joins.csv). It also includes the possible join from 492712 to 493011, even if the count is zero. It includes other joins only when detected. A gap that overlaps the target has `crosses_target=1`. The last column requires a target match in the same pair as the join. Distinct counts collapse identical full read pairs. They cannot identify individual RNA molecules.

## Reproduction

Start in this directory with Python 3.11 or later, curl, a C compiler and vdb-dump on the search path. Use a new directory outside the repository. Allow at least 35 GB for the archives and scan outputs. The scripts use the [shared run table](../gse222464/runs.tsv). They check the original GEO sample descriptions and NCBI archive metadata. They compare archive sizes and MD5 checksums before the scan. Both scans check the total number of pairs for each run.

```sh
work="$(mktemp -d)"
python3 samples.py "$work"
python3 totals.py "$work"
python3 controls.py
python3 fetch_scan.py "$work"
python3 junctions.py "$work" "$work/kdm2b.json"
python3 ../gse222464/count.py "$work"
python3 support.py "$work"
python3 test_joins.py
python3 local_joins.py "$work"
python3 verify_results.py "$work"
```

For this analysis the two scans ran in parallel. Each scan started after the archive passed the checks. The manifest rows follow the order in which the downloads finished.

To check the saved tables without downloading reads, run `python3 test_joins.py` and `python3 verify_results.py` in this directory. The first command checks the join rules on artificial reads. The second compares each sample with the [shared counts](../gse222464/counts.csv).

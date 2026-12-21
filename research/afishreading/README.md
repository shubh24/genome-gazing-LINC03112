# E116 · Do zebrafish ribosomes read A?

**The day 5 sample has a signal near the end of A on chromosome 1. We cannot tell where reading began.** Neither copy of A passed our planned test for reading all three parts of the sequence.

[Plan](PLAN.md) · [48-hour plan](g11_plan.md) · [Methods and reproduction](METHODS.md) · [48-hour data preparation](g11.md) · [Offline check](check.py)

**Follow-up.** The [original reads](../afishraw/README.md) show that the two estimates at the end come from fragments of different lengths with the same left edge. See E121 for the checks. This reuses the same sample.

## What did we measure?

A ribosome reads RNA in groups of three letters. Each group is a codon. A ribosome protects a short piece of RNA, called a footprint. The studies used footprints to estimate a position on the ribosome called the P site. Counts below refer to different positions in public data. Repeated signal at one position can come from copies of the same original fragment.

The [chromosome 1 sequence](../animalstarts/sequences.csv) predicts all 42 human amino acids. The chromosome 9 sequence predicts 41 of them. We checked both copies on both strands.

| Whole-animal sample | Positions in chromosome 1 A | Positions in chromosome 9 A | Positions in the main coding region of *dhrsx* |
|---|---:|---:|---:|
| Six early stages through bud, one sample per stage | 0 in each | 0 in each | 1 to 14 per stage |
| 28 hours | 0 | 0 | 38 |
| 48 hours, separate study | 1 | 0 | 20 |
| Day 5 | **5** | **2** | 34 |

The 48-hour and day 5 measurements use different studies and processing. This is not a matched series of neural cells. The *dhrsx* coding region is much longer than A. Its signals show that the studies can detect ribosomes farther along this gene. They cannot tell us which RNA version carried those ribosomes.

The [earlier RNA study](../animalstarts/README.md) suggested late development as a useful time to check. It used different samples. The present test uses [GSE46512](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE46512) and [GSE53693](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE53693). These are new ribosome data for this investigation.

## What happened at the end?

![Five occupied sites in A on day 5. Two proposed starts lead to the same stop.](end_signal.svg)

On day 5 the chromosome 1 track had the following [five signals](observations.csv). We count letters from zero at the start of A. The stop begins at +126.

| Estimated position | Codon of A | Letter within codon | Signal units |
|---:|---:|---:|---:|
| +62 | 21 | 3 | 4 |
| +66 | 23 | 1 | 2 |
| +118 | 40 | 2 | 6 |
| **+123** | **42** | **1** | **11** |
| **+124** | **42** | **2** | **6** |

When a ribosome [recognizes a stop](https://www.nature.com/articles/nature14896), its P site can sit on the last amino acid codon. The strongest two positions in our [known gene profiles](ends.csv) were three and two letters before the stop. A shows the same pair. Together the two signals account for **17 of 29 units**. They are one letter apart. Only +123 fits the first letter of codon 42. Uncertainty in the estimated position could split one peak across adjacent letters. We cannot count the two positions as independent proof of two reading events.

After seeing this pair, we compared two windows within each of 2,016 known genes. One window contained the last 42 codons before the stop. The other contained the 42 preceding codons. We compared the same two positions in the final codon of each window.

| Question | Final window | Preceding window |
|---|---:|---:|
| Did both positions have signal? | 177 of 2,016 | 24 of 2,016 |
| Did both have signal and account for at least half of the total? | 48 of 2,016 | 1 of 2,016 |
| Same test with 1 to 10 occupied positions in each window | 33 of 878 | 1 of 878 |
| Also require 15 to 58 signal units in each window | 10 of 240 | 0 of 240 |
| Instead require 22 to 36 units and 1 to 10 positions in each window | 0 of 42 | 0 of 42 |

The pattern is consistent with a ribosome reaching this stop. The closest comparison is too small to settle the question. This extra test uses the same day 5 sample. It gives no probability that A was translated. The comparisons do not measure background signals in untranslated RNA. [All groups](end_groups.csv) · [Signal limits](end_amount.csv) · [Individual pairs](end_pairs.csv)

## Why the main test remains open

- **Too few positions.** We required six positions in the expected grouping across all three thirds. Chromosome 1 had only two in that grouping on day 5. There was no signal in its first 14 codons. The [interior](windows.csv) had one position in each of the three groupings. Chromosome 9 had signals at +23 and +79. Neither fits A. Moving each estimate one letter in either direction did not produce a pass.
- **Weak calibration at day 5.** Only 37.4% and 36.9% of occupied positions in [two control sets](calibration.csv) fell in the expected grouping. We required at least 50% in each set. The pattern at the stop can still be informative, but the data cannot establish a preferred reading across A.
- **Another possible start.** The two chromosome 1 RNA models that include A also permit an earlier start 180 letters before A. It would produce a 102-amino-acid prediction with the same final 42 amino acids and the same stop. There was no day 5 signal in the preceding 180 letters. The data are too sparse to exclude this longer prediction. On chromosome 9, a start at −194 could read into A in a different grouping and stop at +67.
- **No repeat at 48 hours.** The [48-hour control sets](second_calibration.csv) passed. The expected grouping held 60.7% and 60.6% of occupied positions. [One position](second_observations.csv) at +110 in chromosome 1 A was outside that grouping. Neither copy showed a signal at its last codon. A [separate RNA profile](second_rna.csv) had signals at only six and two positions in the corresponding 126 letters. This was a different experiment.
- **Mapping has limits.** All 256 tested 27-letter sequences had one exact location in the older genome and no other location within one letter. We verified the same reference letters across both assemblies at the two sites. This cannot certify each original read, its length, its uniqueness across splice junctions or the number of independent molecules.

The strongest next check would use another late-stage sample with enough footprints to compare the upstream region, A and the stop. To distinguish 42 from 102 amino acids, it would help to measure where reading begins. These data cannot establish release of a complete peptide or its location in a membrane.

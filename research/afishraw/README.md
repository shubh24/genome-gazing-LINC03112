# E121 · Do the two day 5 signals come from different RNA positions?

**The two signals come from fragments with the same starting letter.** One fragment is three letters longer than the other. The method uses different rules for the two lengths. That puts the estimated positions one letter apart.

[Plan and changes](PLAN.md) · [Methods and limits](METHODS.md) · [Day 5 profiles in E116](../afishreading/README.md) · [Offline check](check.py)

We checked all **121,349,883 reads** in [SRR836199](https://www.ncbi.nlm.nih.gov/sra/SRR836199). These are the original reads for [the same day 5 zebrafish sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1131537) used in E116. They cannot give independent confirmation.

## What was in the two peaks?

We count letters from zero at the first letter of A on chromosome 1. The final codon occupies +123 through +125. The stop starts at +126. A footprint is the piece of RNA that a ribosome protected. The P site is the estimated position of the ribosome on that piece.

| First letter of footprint | Last letter | Length | Reads | Different insert sequences | Estimated P site |
|---:|---:|---:|---:|---:|---:|
| +112 | +138 | 27 | 11 | 1 | +123 |
| +112 | +141 | 30 | 6 | 1 | +124 |

Each row has one distinct full read sequence, including the extra letters added in the experiment. The 27 letters of the first insert match the first 27 of the second insert exactly. We cannot tell how many original molecules produced these 17 records. We should count **one starting position** here. A footprint that extends past the stop does not establish that the ribosome read past the stop.

The [raw check](overlap.csv) reproduced all seven positions and their counts across the two copies of A. Chromosome 1 had four different starts, five different insert sequences and 29 reads. Chromosome 9 had two starts, two insert sequences and nine reads. A stricter check of the added letters gave the same result. The comparison for the main *dhrsx* coding region recovered 146 of 167 units at matching positions. The search can miss reads.

[Individual footprints](inserts.csv) · [Comparison by position](positions.csv) · [Repetition in known genes](multiplicity.csv)

## Can we trust the assigned positions?

We tested each length separately in two sets of known coding genes. A reliable length had to put at least half the positions and half the reads in the expected grouping in both sets. **None of the six lengths passed.** Within the reserved genes, the strongest grouping had 37.6% of the distinct positions for length 27 and 41.3% for length 30.

Both observed inserts begin 14 letters before the stop. We compared this distance with starts near known stops. The most frequent distance was 12 letters for length 27 and 15 letters for length 30. A distance of 14 letters ranked second by distinct sites for both lengths in the reserved genes.

The [E116 test](screen.csv) still needs six positions in the expected grouping across all three thirds. Using the published positions gave two for chromosome 1 and none for chromosome 9. No length passed calibration. A zero in the calibrated rows means no usable class. The result remains inconclusive.

[Length tests](calibration.csv) · [Known ends](control_ends.csv) · [Decisions](decisions.csv)

## Do known stops show this pattern?

We examined this question after seeing the two lengths. We compared the final 42 codons in each of 1,522 known coding genes with the previous 42 codons of the same gene. We treated the end of the earlier window as a comparison point. These counts give the number of genes that met each condition.

| Condition | At a known stop | At the earlier point |
|---|---:|---:|
| Both positions three and two letters before the endpoint have signal | 124 | 20 |
| One starting letter accounts for all signal at those two positions | 26 | 2 |
| That one start also accounts for at least half of the window signal at the two positions | 9 | 1 |
| A 27-letter insert starts 14 letters before the endpoint | 9 | 11 |
| A 30-letter insert starts there | 82 | 25 |
| Both lengths start there, allowing other signals | 4 | 2 |
| Only these two lengths from that start give the two signals, as for A | 0 | 0 |

The general pattern occurs more often before known stops. The 30-letter insert contributes to this observation. The 27-letter insert by itself gave no such advantage. Neither comparison reproduced the exact pair alone. In 1,340 pairs with the strongest check for a unique genome match, the one-start counts were 24 and one. Matching for coverage left few examples. These comparisons cannot assign a probability to A.

**The data still permit a ribosome to reach this stop.** They give weaker evidence for two separate positions than the original plot suggested. We cannot distinguish a start at A from the possible start 180 letters earlier, which uses the same stop. We have no measurement of a released 42-amino-acid chain.

[All comparison counts](paired_totals.csv) · [Individual windows](paired.csv) · [Contribution of each length](paired_endpoints.csv) · [Mapping check](paired_mapping.csv)

# E125 · Does rat codon 35 occupy the P site while codon 36 occupies the A site?

21 December 2026 UTC · **The data do not establish this pair.** The original report concerns cultured neurons. Our only complete file comes from adult rat brain tissue. The sample types and the position estimates differ.

The ribosome holds the growing chain at the P site. It receives the next amino acid at the A site. The [rat sequence](reference.csv) gives two possible meanings for a label of 35.

| If 35 refers to | P site | A site | Expected first P-site letter |
| --- | --- | --- | ---: |
| P site | 35 · GAC · aspartate | 36 · GCG · alanine | +102 |
| A site | 34 · CGC · arginine | 35 · GAC · aspartate | +99 |

The start of the proposed recipe is +0. Each codon has three letters. The three letters of codon 35 are +102, +103 and +104. Only +102 starts this codon in the proposed reading frame. A footprint is a piece of RNA that a ribosome protected. We estimate the P site from the start of the piece. An estimate can be wrong by one or more letters.

## What happened to the peak?

[Biever, SRR9596299](https://www.ebi.ac.uk/ena/browser/view/SRR9596299) has 31,248,323 reads. For the main check, we required an exact match across each estimated RNA fragment. We used the start positions of known genes to estimate the distance from a read end to the P site. The full calibration used all available controls. The earlier calibration used the first 15,000 control hits.

| Same complete file | Reads in codons 27–41 | At +102 | At +103 | At +104 | Highest three-letter count |
| --- | ---: | ---: | ---: | ---: | --- |
| Full calibration | 34 | **1** | 0 | 5 | 7 at codon 30 |
| Each different full read once | 25 | **1** | 0 | 4 | 7 at codon 30 |
| Each different RNA fragment once | 16 | **1** | 0 | 1 | 4 at codon 30 |
| Earlier calibration, all reads | 56 | **2** | 5 | 6 | 13 at codon 35 |

We found 103 reads with exact fragment matches in this file. The full calibration retained 44 reads of 30 or 31 letters. Of these, 34 had position estimates in the window and 13 were in the expected frame. All six estimates within codon 35 came from the 31-letter group. The five reads at +104 had one fragment sequence and four different full read sequences. Tags can differ even when the RNA sequence is the same. We cannot count independent molecules from these data. The five estimates at +104 were one letter short of the first letter of codon 36. We cannot assign them to either codon with confidence.

With full calibration, only one read had the expected position +102. The earlier calibration added one 32-letter read there. Both reads came from the part of the file that [E008](../pause/report.md) had already examined. Neither calibration found a read at +99. The earlier rule gave 11 estimates in the three letters of codon 35 in the first part. It gave two more in the rest of the file. **Both later estimates were at +103.** These parts belong to one sample.

The other [Biever file, SRR9596297](https://www.ebi.ac.uk/ena/browser/view/SRR9596297), had 10 usable reads in the window we examined. Five had the estimated position +105, the first letter of codon 36. These five had four different full sequences, two fragment lengths and one start. None of the 10 estimates was at +102. We examined only 8.7% of this file.

## Can we check the original observation?

[Anthropic, Conjecture 25, Fig. 2a](https://conjectures.claude.com/genome-gazing/25) reports 86 of 217 footprints at one position in codon 35. It cites [Glock and colleagues](https://pmc.ncbi.nlm.nih.gov/articles/PMC8639352/). Glock estimated **P sites** by fragment length. Anthropic used a separate program. Its methods text does not identify the site convention or each offset used for this count. The published percentages are consistent with a peak in the expected reading frame. A shift of one codon preserves that frame. See the [method check](METHODS.md).

We had parts of two files from the six [Glock runs labelled untreated](coverage.csv). They included 3,648,848 of 530,337,223 reads, or 0.69%. Only three reads had usable position estimates. Two were in the window, one at +81 and one at +106. **There are too few reads to confirm or reject the original observation.** We cannot tell whether the peak occurs in multiple cultures.

A concentration at one position can arise from a delay, from the way the RNA was cut, or from repeated recovery of a fragment. These results give no specific evidence that aspartate followed by alanine causes a delay. To resolve the position, obtain the per-run counts and offsets that produced Fig. 2a, or check the complete untreated Glock files separately.

## Records

[Plan](PLAN.md) · [Methods and commands](METHODS.md) · [Run coverage](coverage.csv) · [Counts and ties](counts.csv) · [All positions](profile.csv) · [Length tests](lengths.csv) · [Offset tests](shifts.csv) · [Controls](control.csv)

# Do ribosomes reach the end of A in human neural cells?

20 December 2026. **We have a weak clue in one neural precursor sample. We could not verify it.** Neither study showed a repeated signal for the last three amino acids of A. These tests cannot tell us whether a cell releases a finished peptide.

## Why look here?

A ribosome reads three RNA letters at a time. A different start can give a different grouping. This grouping is called a reading frame. A and B overlap, so a short fragment of RNA can come from either reading. A ribosome also protects some RNA ahead of where it is reading. We need to estimate the position of the ribosome itself.

We count the first letter of A as zero. B ends at +113 through +115 in the human reference. A codon 39 starts at +114. The last three amino acid instructions in A, numbers 40 through 42, start at +117, +120 and +123. A ribosome reading there in the A frame would be past the normal B stop. This does not tell us where it started.

## Human neurons in GSE180240

We reused the six [earlier neuron files](../initiation/README.md). No position estimate in the main or wider test put a ribosome at the last three codons in any frame. The table counts reads. Each method uses the same samples.

| Three solvent samples | Interior reads in A frame / all three frames | A frame at codons 36–42 | A frame at codons 40–42 |
|---|---|---:|---:|
| Main, 27–30 bases | 2 / 5 | 0 | 0 |
| Wider, 24–35 bases | 15 / 22 | 0 | 0 |
| First 24 bases only | 15 / 23 | 0 | 0 |

One 32-base fragment in the second solvent sample covered the last three codons. Its estimated position was +115, in the third frame. The treatment marks starts and can change reading farther along. One treated fragment of 37 bases fit A at codon 39. It falls outside both length ranges. Moving that estimate one codon forward puts it at 40. This does not repeat in the other samples.

The software kept 70 of 72 ideal fragments for codons 40–42 in the main range. It kept 214 of 216 in the wider range. These checks test the processing rules. They cannot tell how often cells produce such fragments. The small number of observations leaves little ability to detect a real signal.

## Stem cells, neural precursors and neurons in GSE100007

We checked [six earlier scans](../frames/report.md) again. The previous test stopped at the shared region. We included fragments that extend farther. With the earlier requirement of at least 60% agreement in known genes, the results were as follows.

| Stage | Reads with an exact tag and complete matching fragment in the search window, by sample | Distinct groups that passed the older frame check | Groups consistent with A at codons 40–42 |
|---|---|---|---|
| Stem cells | 0, 0 | 0, 0 | 0, 0 |
| Neural precursors | 12, 7 | 0, 2 | 0, 1 |
| Neurons | 2, 26 | 0, 0 | 0, 0 |

One 28-base fragment in the second precursor sample started at +107. The earlier control put 112 of 163 observations in one frame. In that frame, all three possible positions fit A at codon 40, 41 or 42. Four additional reads had the same molecular marker and differed only at one letter in the sample tag. We counted no extra support from them. The other passing group started at +92. It could still be at codon 35. Lowering the requirement to 50% gave no more groups in the last three codons.

**Why the old control gave too much confidence.** We reproduced the original counts. A single position in a known gene called CAPNS1 contributed 74 of the 112 observations in the most common frame. All 74 matched the first 21 letters. None matched all 28 letters of the selected reference at that position. We do not know why. [Counting each position once](influence.csv) gave 39 of 90 in the most common frame. Both the count and the share fall below the earlier requirements.

**The additional control did not pass.** We checked the same length against 15,144 known genes outside chromosome 19. Only 539 of 1,305 observations (41.3%) agreed with the most common frame. This falls below even the lower requirement. The individual sample provides no reliable position estimate. More independent samples and stronger agreement on known genes would be necessary.

[Plan](PLAN.md) · [Methods](METHODS.md) · [Neuron counts](neurons.csv) · [Developmental counts](development.csv) · [Individual estimates](stages.csv) · [Frame control](phase.csv) · [Recovery](recovery.csv)

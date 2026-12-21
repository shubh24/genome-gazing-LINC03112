# Sequences like A in jawless fish

20 December 2026 · [Plan](PLAN.md) · [Methods](METHODS.md) · [Sites](sites.csv) · [Genome counts](summary.csv)

**Two jawless fish have strong DNA matches to A.** Sea lamprey has two matches on separate chromosomes of the same primary assembly. Atlantic hagfish has one. This extends the [cartilaginous fish comparison](../pondfish/README.md) to a different group of vertebrates. These are predictions from DNA. They cannot establish that cells make these chains.

| Reference | Coordinates including stop, one-based | Predicted amino acids | Matches to human A across 42 positions | Human positions 33, 38, 40 |
|---|---|---:|---:|---|
| [Sea lamprey, chromosome 18](https://www.ncbi.nlm.nih.gov/nuccore/NC_133684.1?from=9814347&to=9814475) | 9,814,347–9,814,475 (+) | 42 | 34 | C, Y, Q |
| [Sea lamprey, chromosome 61](https://www.ncbi.nlm.nih.gov/nuccore/NC_133727.1?from=10340345&to=10340476) | 10,340,345–10,340,476 (−) | 43 | 34 | C, Y, P |
| [Atlantic hagfish, chromosome 12](https://www.ncbi.nlm.nih.gov/nuccore/NC_090433.1?from=81570757&to=81570885) | 81,570,757–81,570,885 (−) | 42 | 35 | C, Y, H |
| Human, X and Y | 2,584,026–2,584,154 (−) | 42 | 42 | C, C, H |

The chromosome 61 comparison starts at CAC. The preceding triplet is ATG. Starting there gives one extra amino acid at the beginning. The other two matches start at ATG in the aligned position. All three end with TGA. [Direct NCBI records](verification.csv) confirmed all three sequences and the extra ATG. They cover the same assemblies.

The last part of the proposed membrane segment matches closely. All three preserve positions 19–37 of human A, including cysteine at 33. At position 38 all three have tyrosine in place of cysteine. Neither lamprey copy has histidine at 40. If these sequences have a shared function, this weakens a requirement for all three human residues in that function. None has an ATG exactly 106 letters before its proposed start.

## How unusual are these matches?

Among 900,751,516 continuous lamprey windows of 42 amino acids, two matched 34 positions. All others matched at most 15. Among 1,760,468,649 hagfish windows, one matched 35. All others matched at most 16. The same search of 803,809,737 human windows found only the two expected copies above 16 matches. These are overlapping windows from [three reference assemblies](histogram.csv). The counts are descriptive. The test misses interrupted or substantially changed sequences.

## What is nearby?

The complete lamprey chromosome 18 sequence is in the first exon of [predicted noncoding RNA XR_012942191.1](https://www.ncbi.nlm.nih.gov/nuccore/XR_012942191.1), bases 1,334–1,462. Exons are sections retained in the RNA model. The other two regions have no overlapping exon in the tested RefSeq files. Lamprey chromosome 18 and hagfish chromosome 12 each have an [SLC25A15 annotation](markers.csv) nearby on the same strand. Each also has a nearby gene annotated as similar to an ADP/ATP translocase.

We could not establish the presence or loss of a nearby DHRSX gene. Neither gene map supplied a DHRSX or ZBED1 label. A [local sequence search](local.csv) did not find an exact seven-amino-acid match to human DHRSX within 400,000 bases on either side of these sites. Distant genes can change enough to evade this test. These results suggest an older shared sequence. More evidence about neighboring genes and the history of the copies would be necessary to assign a common ancestor or a date.

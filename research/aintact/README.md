# Did a study of intact proteins in human brains identify A?

20 December 2026 · [Plan](PLAN.md) · [Methods](METHODS.md) · [Counts](summary.csv)

**We found no match for A in the two published tables.** The tables do contain two other known peptides of similar length. Neither has a segment as strongly water-repelling as the predicted membrane anchor of A.

## What was measured

[Fulcher and colleagues](https://pmc.ncbi.nlm.nih.gov/articles/PMC12173667/) examined prefrontal brain tissue from 103 people. They measured proteins without first cutting them into small pieces with an enzyme. This method is called top-down mass spectrometry. A measured form can still be a piece of a larger protein that was already present in the sample.

The authors identified 11,782 protein forms. They selected some for two tables. One table uses signal strength and the other uses counts of spectra. A spectrum records the masses and intensities of charged particles. The two tables share 5,332 form identifiers.

| Published table | Form identifiers | Different amino acid sequences | Forms of length 42 |
|---|---:|---:|---:|
| [S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12173667.1/mmc1.xlsx) | 6,124 | 4,719 | 142 |
| [S2](https://pmc-oa-opendata.s3.amazonaws.com/PMC12173667.1/mmc2.xlsx) | 7,510 | 5,854 | 180 |
| Both tables, counting each identifier once | 8,302 | 6,317 | 200 |

This is one study. The counts describe different protein forms. They do not give the number of people who produced a particular peptide.

## Sequence and mass

- None of the 8,302 forms had the [42 amino acids of A](../kozak/example.csv). No row contained its first eight or last eight amino acids in sequence. The longest [continuous match](matches.csv) anywhere in A was five amino acids, even when we treated leucine and isoleucine as equivalent.
- The predicted mass of unmodified A is **4,790.6385 daltons**. The dalton is a unit of molecular mass. The closest published value differed by 46.9 parts per million. This exceeds the study's starting tolerance of 15 parts per million.
- One of five [additional mass checks](masses.csv) found a close value. The check assumed removal of the first amino acid and addition of an acetyl group. The authors assigned the measured form to a different 45-amino-acid segment of MAP2. Its sequence does not match the predicted 41-amino-acid form. We found no evidence to change that assignment.

## How informative is this result?

The [control sequences](controls.csv) for amyloid beta 40 and 42 each had a full sequence match and a mass match within 0.2 parts per million. Both controls came from the known protein APP. These controls verify the calculation and show that the tables include peptides of this length.

We also checked a different property. The [earlier membrane test](../location/README.md) found a long stretch of A that repels water. We applied the same calculation to each published sequence.

| Group | Forms long enough for the test | Highest mean score for 19 consecutive amino acids |
|---|---:|---:|
| Predicted A | 1 | 3.3368 |
| Published forms of length 42 | 200 | 1.5474 |
| All published forms | 8,292 | 2.3105 |

Ten forms had fewer than 19 amino acids. [No eligible form](windows.csv) reached the score of A. The study therefore offers no positive control with this combination of size and water-repelling sequence. This comparison cannot tell us whether such proteins were present or how often the method would detect them.

## What remains open

The authors used a protein search library. We could not verify whether that library included A. We checked published assignments. The study also reported 3,480 forms outside these two tables. The original samples were adult tissue. They cannot by themselves settle whether developing neurons produce A.

This analysis adds a different study to the [earlier brain search](../brainserca/README.md). It does not test release from the ribosome or function. A useful next comparison would include a sample with a verified small membrane protein whose sequence has a similar water-repelling segment.

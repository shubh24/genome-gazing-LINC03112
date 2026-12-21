# Did the human brain experiment recover the predicted peptide?

**We found no convincing LINC03112 peptide match. One short TUNAR candidate needs more evidence.** We detected known fragments of SERCA2. This experiment cannot exclude either small product or test the function of the pump.

## What the experiment measured

The [published study](https://pmc.ncbi.nlm.nih.gov/articles/PMC3916648/) used brain tissue from one person. It collected proteins from the extract with a protein called FE65. A second protein, APP, served as the control. The researchers did not use SERCA2 as the bait. They could therefore miss a true partner of SERCA2.

We checked the [authors' workbook](workbook.csv). Their counts for SERCA2, the calcium pump, were 6, 4 and 3 with FE65. The three controls had 1, 0 and 1. These are repeated measurements of preparations from one extract.

We also checked the 88,746 rows in the [deposited peptide reports](reports.csv). They contain [29 assignments](published.csv) to SERCA2 before the final protein filter. None match the expected LINC03112 fragments. The original search used a protein library from 2011. This is why we also examined the recorded measurements.

## Results from all 60 peak lists

All 60 files passed the size and checksum checks. They contained 945,117 spectra. A spectrum records the masses and intensities of ions. Seven records lacked a usable charge of at least two. We tested 945,110 spectra.

| Sequence | Spectra with compatible mass | Passed fragment test | Passed shuffle test |
|---|---:|---:|---:|
| LINC03112 first piece | 1,434 | 0 | 0 |
| LINC03112 middle piece | 24 | 0 | 0 |
| LINC03112 last piece | 146 | 0 | 0 |
| TUNAR first piece | 1,089 | 0 | 0 |
| TUNAR last piece | 36 | 0 | 0 |
| TUNAR first piece without initial methionine | 383 | 1 | 1 |
| TUNAR longer first piece, separate test | 1,869 | 0 | 0 |

The [primary screen](summary.csv) used a mass tolerance of 25 parts per million. No LINC03112 candidate passed among 1,604 compatible masses. We also used the study's mass and fragment tolerances. None of the 641 compatible masses passed that test. The [longer TUNAR test](tunar_extra.csv) covered MVITSENDEDRGGQEK, with and without oxidation and acetylation.

We found [a matching peak list](mapping.csv) for every report file. All 60 fraction numbers agreed. The selected FE65 control fragment passed in 738 spectra with FE65 and 81 with APP. The selected APP fragment passed in 446 spectra with APP and 75 with FE65. These checks support the group labels.

Of [29 reported SERCA2 assignments](calibration.csv), 27 had one nearby mass of the same charge for that sequence in the corresponding file. Two had multiple possibilities. Using the nearest, eight passed the primary screening rules and nine passed the second set. Our independent search of the same files also found other candidate spectra. After [comparison with human protein sequences](competition.csv), nine SERCA2 fragment matches remained under the primary rules. Seven occurred with FE65 and two with APP. Some fragments are shared with other proteins. The controls show that the search can recover some known sequences. It also misses many reported assignments.

[Counts by sample](runs.csv) and [candidate scores](candidates.csv) give the details. The files contain the results of a new analysis of existing data.

## A short TUNAR candidate

One spectrum in an **APP control** passed both initial tests for a possible TUNAR fragment. It was scan 3760 in OVII03997. This assignment requires removal of the first methionine and addition of an acetyl group. It also needs an isotope correction of two units in the intact mass test. We found no corresponding assignment in the linked peptide report. This is a candidate for review. It does not establish that the sample contained TUNAR.

- [Six break positions](ions.csv) out of nine matched. Five of the six matches had charge two. The matches accounted for 25.7% of the intensity in the 50 largest peaks.
- The candidate passed at fragment tolerances of 0.50 and 0.30. The study used 0.50. At 0.20 the candidate had only five matching break positions. All nine retained SERCA2 matches still passed at 0.20. See [the tolerance check](tolerance.csv) and [the controls](control_tolerance.csv).
- The candidate beat all 499 shuffles on that single spectrum. We also tested how often a shuffled sequence would match **any** spectrum with a compatible intact mass. Among the 383 compatible spectra, 15 of 499 shuffled sequences achieved at least the observed maximum. Nine also passed the break and intensity requirements at that score. See [the wider check](shuffle_maxima.csv).
- The candidate scored higher than the alternatives in our limited protein library search. [A broader comparison](../sercacheck/brain.md) found a different fragment with a higher score. The alternative explained too little intensity to pass the same screen.

## Why a missing match is weak evidence

Trypsin cuts the proposed 42-amino-acid product into three expected pieces. One piece is very water repellent. Another is only eight amino acids long. The instrument might not record enough information to identify these pieces.

The [size check](size.csv) linked 1,005 of 1,354 distinct accession labels in the peptide reports to reviewed human sequences. The shortest matching reference protein had 93 amino acids. We could not match the other 349 labels directly. This check cannot establish a size limit for detection. It shows that the larger proteins in the reports do not demonstrate recovery of a product this small.

The experiment cannot show whether the predicted peptide changes calcium movement. It also cannot tell whether the donor's brain made RNA with the 129-base sequence at the time of collection.

[Study files](https://www.ebi.ac.uk/pride/archive/projects/PXD000437) · [Methods and reproduction](METHODS.md)

# E124 · Rat A in the Biever protein study

**Paused on 20 December 2026 at the user's request.** The table search is complete. We checked two candidate spectra and one control before stopping. Both candidate spectra favor other sequences. We found no direct evidence for the predicted rat A peptide in these checks. The other candidates remain unresolved.

## What the study could detect

The [Biever paper](https://doi.org/10.1126/science.aay4991) reported both ribosome data and [protein data from rat hippocampus](https://www.ebi.ac.uk/pride/archive/projects/PXD016552). [E072](../pause/report.md) used its ribosome run SRR9596299. We could not establish that the protein and ribosome samples came from the same animals. The study describes three neuropil preparations. The public sample list has six groups of three technical runs. We searched all 18 runs without assigning individual animals or tissue compartments.

The study cut proteins into smaller pieces. Its search software excluded pieces above 4,600 daltons. The complete 42 amino acids of rat A would weigh about 4,745 daltons before treatment. They would weigh about 4,859 after the study's two cysteine changes. **The study could not list an intact A chain as one identified peptide.** Eleven predicted forms of its smaller pieces fit the search limits. We do not have the original 2017 protein library. It might omit A.

## Results from the complete table

We verified the full [evidence table](archive.csv). Its 1,031,463 rows include 1,103 reverse sequence controls and 8,851 possible contaminants. We excluded these two groups.

| Remaining observations | Rows | Distinct assigned sequences | Sequences with eight consecutive amino acids of rat A |
|---|---:|---:|---:|
| With a fragment scan | 658,415 | 58,504 | 0 |
| Assignment transferred from another run | 363,094 | 45,965 | 0 |

These groups can share sequences. Rows are observations. They are not independent samples. The original search did not provide all unassigned scans in this table. We did not download the 39.23 GB of instrument files.

We also checked the mass of each ion selected for fragmentation. We used charges 2–5 and no adjustment for isotopes. The study's tolerance of 4.5 parts per million gave **110 matching scan references**. The wider limit of 5 parts per million gave **115**. These counts overlap.

| Form of the first piece | At 4.5 parts per million | At 5 parts per million |
|---|---:|---:|
| Unchanged | 26 | 28 |
| Acetyl group added at the start | 35 | 35 |
| Oxygen added | 15 | 15 |
| Both changes | 34 | 37 |
| All other pieces | 0 | 0 |

The study assigned the 115 observations to [23 other sequences](alternatives.csv). Three also appeared among the possible alternatives in [E119](../aratpieces/alternatives.csv). The calculated mass of the assigned sequence was also within the 5 parts per million limit for 102 of the 115 observations. An isotope adjustment of up to two steps increases the 115 to 1,167. This looser count cannot identify A.

## What the individual spectra show

A spectrum records the smaller fragments that the instrument made from an ion. These fragments can distinguish two pieces with almost the same mass. We counted how many possible breaks in each sequence agreed with the measured fragments.

| Scan | Rat A breaks | Other sequence | Breaks for the other sequence |
|---|---:|---|---:|
| Run 15, scan 35807 | 1 of 9 | ILSCGELVPK | 6 of 9 |
| Run 1, scan 23324 | 2 of 9 | AAIQSQLDGVR | 8 of 10 |
| Run 9, scan 55614 | Control | ATP5ME piece ELAEAEDVSIFK | 9 of 11 |

For the first scan, the oxygenated A piece and ILSCGELVPK both weigh 1,114.60563 daltons to five decimal places. Their fragment patterns differ. The main test required six breaks for the A piece. Neither candidate passed. The alternatives and the control passed under all three scoring settings. This one control shows that the method can recover one known small membrane protein piece. It cannot estimate our ability to detect A.

## What remains unresolved

We selected 30 candidate scans and five controls. We obtained 2 of the 30 and 1 of the 5. Among the remaining requests, 15 timed out and one returned a server error. We stopped three requests. Thirteen had not started. The [request record](available.csv) accounts for each selection. Only two of the 115 unadjusted mass matches had a fragment check. The other 113 remain untested by our fragment comparison. A failed request has no biological meaning.

This test cannot resolve whether a ribosome completes A, whether the whole chain survives, or whether it stays in a membrane. It cannot establish what human neurons produce. No further requests or searches are active.

[Plan](PLAN.md) · [Methods](METHODS.md) · [Sources](sources.csv) · [Counts by run](runs.csv) · [Mass checks](isotopes.csv) · [Selection](selection.csv) · [Verified spectra](spectra.csv) · [Scores](scores.csv) · [Offline verification](check.py)

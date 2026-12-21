# E114. Is there a separate time signal at the mass of the A start?

**We found no distinct group in three or more brains during the main separation.** Two small groups each occurred in two brains. Time alone cannot identify a peptide.

The start of A can have the same mass as a piece of actin. Actin is a common cell protein. The instrument separates peptides before it measures their fragments. Different peptides of the same mass can leave the separation column at different times.

We reused 70 runs from ten human brains in [PXD027456](https://www.ebi.ac.uk/pride/archive/projects/PXD027456). Each brain contributed seven fractions. [E102](../afractions/README.md) found 299 scans near the target mass. The study assigned 183 to actin and 54 to another peptide, ELLAVPDNYK. It gave no assignment for 62. We used the scan times for all 299 records. [E111](../aactin/README.md) checked fragments in 82 of them.

## Where the 62 unassigned scans occurred

| Time in the experiment | Scans | What we found |
|---|---:|---|
| Main separation, near actin | 11 | Each was within half a minute of an actin scan in the same run. |
| Main separation, away from both named peptides | 6 | These formed two small groups and one single observation. |
| Return to the starting solvent | 45 | Actin also had 41 assigned scans in this part of the run. |

## Why the large late group is hard to interpret

Our first test used one reference time per known peptide. It flagged 18 unassigned scans in 16 runs from eight brains near minute 189. **Seven assigned actin scans also fell inside that time interval.** The test had missed a second group of actin readings.

We then checked the [published solvent schedule](https://academic.oup.com/braincomms/article/4/3/fcac103/6571606). At minutes 186 to 200, the system returns to its starting conditions. All 45 late unassigned scans occurred in this phase. Of these, 43 were within half a minute of an actin scan from another brain. We used original times for this comparison. The correction for differences between runs was unreliable this late.

We checked 1,173 other peptides. For 50 of them the study reported the same peptide early and late in at least one run. We cannot say that actin caused each unassigned signal or that material remained in the equipment from an earlier run.

## Six early scans

We repeated the test for the main separation alone. We corrected times for small differences between runs. The same six scans stayed separate when we changed the time limit from 0.25 to 2 minutes.

| Corrected time in minutes | Scans | Runs | Brains | Fractions | E111 indices |
|---|---:|---:|---:|---|---|
| 16.76 | 1 | 1 | 1 | 6 | 22 |
| 47.05 to 47.11 | 2 | 2 | 2 | 7 | 29, 101 |
| 71.29 to 71.44 | 3 | 3 | 2 | 2, 3, 4 | 49, 57, 174 |

The two scans near minute 47 were both in the liquid fraction. The three scans near minute 71 were in pellets. These six scans came from four brains in total. The counts overlap. [E111](../aactin/outliers.csv) checked five of the six. None passed the main fragment test for A or any other tested sequence. We had no fragment record for index 174.

A scan marks one measurement. We did not measure the full shape of each peak. A and actin could leave the column together. This test cannot exclude A.

See the [test plan](PLAN.md), [methods](METHODS.md), [phase counts](phases.csv), [six scans](main_windows.csv), [late comparisons](late.csv) and [all 299 measurements](times.csv).

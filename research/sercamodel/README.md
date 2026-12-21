# Does the LINC03112 segment stay near SERCA2?

**The result depends on the starting angle.** We cannot conclude that the proposed peptide binds SERCA2. We cannot rule out binding at this site or elsewhere. These calculations use a proposed peptide sequence. They do not show that a human cell produces the peptide.

## What happened before the main measurement?

The model places each peptide near a proposed site on the pump. It lets the molecules move for 100 picoseconds before the main measurement. This preparation is called equilibration. Its name does not guarantee that the system reached equilibrium.

We counted how many of 18 positions on the pump were within 0.60 nanometres of the peptide. The control uses the same amino acids in a different order. Each row below represents one run.

| Segment | Angle | Before preparation | After preparation | Average during next nanosecond | Last frame |
|---|---:|---:|---:|---:|---:|
| LINC03112 | 0° | 0 | 1 | 3.43 | 3 |
| Shuffled LINC03112 | 0° | 0 | 2 | 4.49 | 5 |
| LINC03112 | 180° | 0 | 9 | 4.88 | 5 |
| Shuffled LINC03112 | 180° | 0 | 0 | 0.61 | 1 |
| pTUNAR | 0° | 0 | 1 | 4.79 | 5 |
| Shuffled pTUNAR | 0° | 0 | 3 | 3.63 | 5 |
| pTUNAR | 180° | 0 | 2 | 2.11 | 2 |
| Shuffled pTUNAR | 180° | 0 | 2 | 3.26 | 4 |

For LINC03112 the difference from its control was −1.06 positions at 0° and +4.27 at 180°. The average across angles was 4.15 for LINC03112 and 2.55 for the control. The result at 180° accounts for the entire positive difference. The direction also reversed at 0.50, 0.70 and 0.80 nanometres.

**The advantage appeared during preparation.** At 180° the first saved LINC03112 contact occurred at 17.5 picoseconds. The control had no contact at this site in any saved preparation frame. At 0° the control reached the site first. We cannot isolate the cause. The initial offset differed between angles. The surrounding molecules also had different starting positions. Each sequence had one shuffle and one run per angle. The 101 frames in each run are related measurements.

The two pTUNAR means across angles both round to 3.45. The [pTUNAR study, Figure 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC8758570/) reported an association with SERCA2 in cells. It did not establish the location of a contact. We selected a site from a [structure with sarcolipin](https://www.rcsb.org/structure/4H1W). A failure to distinguish pTUNAR from its control at this site cannot disprove the cell result.

[Preparation](stages.csv) · [Main measurements](contacts.csv) · [Run summaries](summary.csv) · [Methods](METHODS.md)

## Earlier test with fixed structures

Two online prediction attempts returned errors. We obtained no usable online model. The local test compared 19 amino acids with contact patterns from two known structures. It asked whether the original order of the amino acids scored higher than rearrangements of the same segment.

| Pump structure | Comparison segments scored below LINC03112, out of 10 | Shuffles that equalled or exceeded LINC03112, out of 1,000 |
|---|---:|---:|
| [SERCA2a 7BT2](https://www.rcsb.org/structure/7BT2) | 8 | 590 |
| [SERCA2b 6LLE](https://www.rcsb.org/structure/6LLE) | 10 | 171 |
| [SERCA2b 7W7W](https://www.rcsb.org/structure/7W7W) | 10 | 522 |

The comparison with other sequences looks more favourable than the comparison with shuffled copies. The latter preserves the amino acid composition. In two of three structures, more than half the shuffles did as well or better. The comparison segments have no verified absence of binding. The three models share templates. These results cannot measure a binding probability.

[All scores](ranks.csv) · [Shuffle counts](shuffles.csv)

## Decision

Keep the pump hypothesis open. A useful test of the method would use a regulator with a measured binding location. Reserve its experimental contacts for evaluation. Starting with the regulator already in its measured position could bias that test. Require a consistent result across independent starts and several shuffled controls before interpreting LINC03112. Even success would leave calcium transport and natural peptide production untested.

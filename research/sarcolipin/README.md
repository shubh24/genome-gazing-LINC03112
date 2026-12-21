# Can we reproduce a known sarcolipin interaction?

**None of the four starting angles passed. We did not repeat the LINC03112 simulation.** The method could keep much of a supplied arrangement in one extra run. It did not reliably recover that arrangement from nearby positions.

![Sarcolipin and control results at each starting angle](contacts.svg)

## What we expected

The [laboratory structure 4H1W](https://www.rcsb.org/structure/4H1W) shows rabbit sarcolipin with rabbit SERCA1a. We selected 28 pairs of positions close to each other in that structure. For example, position 93 on the pump is near position 22 of sarcolipin. Each score measures how many of the 28 pairs were close on average. These distances do not measure chemical bonds or binding strength.

We recorded the [decision rule](PLAN.md) before the runs. At three or more angles, the original sequence had to recover at least 50% of the pairs and exceed its shuffled control by 10 percentage points. The control has the same amino acids with the two ends fixed. Its middle 19 amino acids are in a different order. We have no experimental evidence that this control cannot bind.

## Eight runs from nearby positions

All runs began with zero of the 28 pairs. We used the same 0.90 nanometre displacement at each angle. We scored 51 frames during the last half of each one-nanosecond run. Each row represents one run per sequence. The frames are repeated measurements within that run.

| Starting angle | Sarcolipin | Shuffled segment | Difference in percentage points | Pass |
|---|---:|---:|---:|---|
| 0° | 1.05% | 8.19% | −7.14 | No |
| 90° | 0.00% | 0.00% | 0.00 | No |
| 180° | 6.37% | 2.87% | +3.50 | No |
| 270° | 7.63% | 0.98% | +6.65 | No |

At 270°, the segment was close to **15.90 of 18 pump positions** on average. But it recovered **2.14 of 28 specific pairs**. It was near the correct region with a large rotation error. The [proximity analysis](proximity.csv) uses the earlier distance rule for the first number. The second number uses the new rule. This helps explain why high contact counts in the [earlier LINC03112 simulation](../sercamodel/README.md) were weak evidence for a specific interaction.

## Extra run from the measured position

After the angle test failed, we asked a different question. Can the model keep the contacts if we supply the arrangement? We converted the experimental coordinates directly into the simplified model. The conversion left 16 of the 28 pairs within the specified distance in the starting box. We measured 23 after preparation. During the scored period, the mean was **18.25 of 28 pairs (65.20%)**.

This [single extra run](retention.csv) had no matched shuffle. It used a different starting shape, some different side chain parameters and a new membrane preparation. We cannot attribute the difference to position alone. It cannot count as a fifth angle or satisfy the original decision rule.

## Additional checks and limits

- A second laboratory structure, [3W5A](https://www.rcsb.org/structure/3W5A), had [20 of the same 28 pairs](structures.csv). These two structures differ even under the same distance rule. This comparison supports the choice of contact region. It does not validate the model.
- The [lipid check](lipids.csv) found membrane particles near some positions that sarcolipin would occupy in the measured arrangement. They could interfere with its return. They could also fill space that was already empty. The data cannot distinguish these explanations.
- All nine simulations reached the end. Initial constraint warnings stopped after energy minimization. All eight primary runs passed the [technical checks](run_checks.csv). Independent calculations agreed on the number of recovered pairs for each saved frame.
- The test used short segments, a partly fixed pump and a short time period. It used rabbit SERCA1a. It cannot settle whether human cells produce a LINC03112 peptide, whether it binds SERCA2b or whether it changes calcium movement.

A useful next check would start with several independent copies of the measured arrangement and small displacements. Change one condition at a time. Test whether the method separates sarcolipin from multiple shuffled sequences before using it to interpret an unknown peptide.

[Simulation methods](METHODS.md) · [Scoring](PAIRS.md) · [Independent checks](QUALITY.md) · [Extra run](BOUND.md) · [Reproduction](REPRODUCE.md)

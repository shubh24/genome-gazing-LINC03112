# E117 · Which parts of A stay the same across mammals?

20 December 2026 · [Plan](PLAN.md) · [Methods and reproduction](METHODS.md) · [Snowshoe hare](HARE.md) · [Rat and mouse](RODENTS.md)

**In 322 of 323 mammal species, positions 19–37 specify the same 19 amino acids as in human A.** We found no convincing evidence for a particular side of a membrane helix. We cannot tell whether cells make the peptide or whether it binds another molecule.

We compared one genome per species with the human reference. We used intact predictions from [E073](../kozak_mammals/README.md). We excluded humans and the ten other species that also occurred in [E098](../pondaudit/TAIL.md). This is a new calculation on existing DNA. It cannot estimate how often the full recipe exists in mammals.

![Positions that differ from the human prediction and a view down a possible helix](positions.svg)

## The DNA can change while the predicted sequence stays the same

| Compared with human A | Positions 19–37 | Other positions, 2–18 and 38–42 |
|---|---:|---:|
| Identical DNA | 73 | 15 |
| Different DNA, same amino acids | 249 | 265 |
| At least one different amino acid | 1 | 43 |
| Total species | 323 | 323 |

[Counts and denominators](regions.csv) · [All 42 positions](sites.csv) · [Differences per assembly](records.csv)

Across the whole chain, 280 of the 323 species match all 42 predicted amino acids. Position 1 must be methionine to enter this sample. Another 29 positions are identical across the sample. These include the three proposed zinc sites at 33, 38 and 40. At position 38, 300 species use a different DNA triplet for the same cysteine. This pattern supports conservation of the amino acid. It cannot establish zinc binding.

### Which mammals differ?

The only exception **in this panel** is the snowshoe hare. Its sequence differs at positions 19, 21 and 36. We found the same 129 DNA letters in a [second snowshoe hare genome](HARE.md). The presence of similar copies limits interpretation.

The alignments missed both rat and mouse at this site. The [separate rodent comparison](RODENTS.md) gives **323 matches in 325 species** when we add the direct references. Rat and hare both have alanine at 36 where human A has valine. Mouse matches at all 19 positions. An older dog sequence also has changes at 34 and 35. The newer dog records disagree with that sequence. We cannot assume that a difference in a genome is harmless or that the predicted chain works.

## Are 19 and 37 special boundaries?

The [lamprey and hagfish observations](../adeep/README.md) suggested this interval. We gave equal weight to each of 162 genera. After this adjustment, 0.0975% of the amino acids in the interval differed from human A. The value for the remaining 22 positions was 1.3094%. A genus is a group of closely related species. Giving equal weight to genera reduces the effect of repeated sampling.

We checked all 23 possible groups of 19 consecutive positions between 2 and 42. Five had fewer weighted differences than positions 19–37. Five tied, including 19–37. The lowest values were at 20–38, 22–40 and 23–41. These groups overlap.

We also put the 41 site values into 25,000 random orders. A particular window matched or exceeded the observed conservation 467 times. At least one window did so in 3,531 orders (14.1%). The second comparison allows a search for the best position. The data support a broad region of high conservation. They do not establish two exact boundaries or the age of the region.

[Window counts](windows.csv) · [Random orders](null.csv) · [Other samples and weights](sets.csv) · [Ancestry check](trees.csv)

## Is one side of the possible helix more conserved?

The water-repelling region from [E004](../location/README.md) spans positions 11–29. A helix is a chain that turns around an axis. We placed these positions on an ideal helix. We have no measurement of the actual shape.

Five positions differed in at least one species. Position 12 differed in 28 species. Positions 15, 18, 19 and 21 each differed in one. In 10,309 of 25,000 random orders (41.2%), the weighted pattern was at least as strong as the observed one. The method detected an artificial one-sided pattern in the control.

In the diagram, all five positions with differences fit in half a circle. We followed up that observation without counting how often each position differed. Of 11,628 possible sets of five positions, 3,234 (27.8%) also fit in half a circle. This is insufficient evidence for a distinct side.

Only positions 19–29 are in both proposed regions. Both changes there come from the hare. Without that species, there are no changes in the overlap. With so little variation, this test cannot exclude a contact surface. The tail beyond the predicted helix needs separate structural evidence.

[Helix test and controls](face.csv) · [Half-circle check](sectors.csv) · [Offline verification](check.py)

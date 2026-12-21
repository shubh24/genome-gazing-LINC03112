# E120 · Does a single-cell study of rat hippocampus show the complete chain of A?

**We found no convincing match. The study could have missed A.** This is a new calculation on published rat protein data. Earlier ribosome measurements motivated the test. We have no evidence that these are the same animals or cells.

The [study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12404177/) measured proteins in 10,809 cells from the hippocampus, a part of the brain. It published a list of 566 detected masses for the first 5,272 cells. A separate search gave 165 named protein forms. The authors used those same 165 forms to score the other 5,537 cells. The second table cannot identify a protein missing from that list.

## Did any measured mass fit?

A dalton (Da) is a unit of mass. We used the [rat prediction](../animalstarts/sequences.csv) of 42 amino acids. Six differ from human A. The unmodified rat chain has a predicted mass of **4,744.5967 Da**. We compared eight possible forms of the complete chain with the 566 masses. This step allowed a match even if the study had no name for it.

| Check | Result |
|---|---|
| Closest mass to unmodified A | 4,743.40 Da. The difference is 252.22 parts per million (ppm). |
| Smallest difference across all eight forms | 30.76 ppm. The observed mass of 4,786.46 Da was closest to the prediction of 4,786.6072 Da for A with an acetyl group. |
| Matches at our 10 ppm limit or the study's 3 ppm limit | Zero at either limit. |
| Other checks | No match after allowing two isotope steps in either direction. No match for four predictions without the first amino acid. |

Neither the 165 named forms nor the 23 masses in the tissue fragmentation table fit the eight predictions. The study measured fragments for selected proteins only. We had no fragment spectrum that could establish the sequence of A.

## Could the test have found A?

The study searched masses from 4,000 to 70,000 Da. The 566 measurements include 32 below 5,000 Da. The mass of A fits the range. Three limitations matter.

1. **The list of possible proteins lacks A.** The 7,054 sequence records in the authors' search library gave 5,891 different sequences. None contained eight consecutive amino acids of rat A, even after allowing the two letters I and L to match.
2. **The two procedures recovered different signals.** Only 14 of the 165 theoretical masses had a match among the 566 measured masses within 10 ppm. The two procedures used the same material. The 566 measurements cannot represent every protein that was present.
3. **We lack a similar positive control.** We reproduced the rounded masses of 162 named forms. They gave 153 different amino acid chains. The shortest had 43 amino acids. None had a 19-amino-acid section as water-repelling as the strongest section of rat A.

We checked the published tables. We did not reprocess the original single-ion data. These results cannot settle whether a rat neuron releases the complete chain of A.

[Plan](PLAN.md) · [Methods and access limits](METHODS.md) · [Mass comparisons](mass.csv) · [Mass ranges](mass_ranges.csv) · [Sequence checks](chains.csv) · [Controls](controls.csv) · [Sources](sources.csv)

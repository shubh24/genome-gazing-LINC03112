# What can the last seven amino acids tell us?

20 December 2026. This is a new calculation on the same public alignment. It is not an independent experiment.

**A pause at codon 35 cannot explain the entire pattern by itself.** The last seven amino acids do not yet exist when the ribosome reads codon 35. If only the growing peptide at codon 35 mattered, its action would place no direct requirement on the amino acids at positions 36 to 42.

## Check the end of A

We compared the predicted end of A in 38 nonhuman assemblies with the human reference. The DNA at positions 36 to 42 differed in 32 of 38 comparisons. These 38 assemblies carried 16 different DNA strings there. Yet **37 of 38 predicted the same last seven amino acids** as human. The only exception was hetGla2. It has leucine in place of isoleucine at position 42. See [individual comparisons](tails.csv) and [codon counts](sites.csv).

The last three positions, 40 to 42, fall after the human B stop. Their DNA differed in 23 of 38 comparisons. Their predicted amino acids matched in 37. In other species B can extend farther. We also checked all 36 overlapping seven-amino-acid windows in A. Of these, 25 had at least 37 matches. The tail is typical of the strong conservation across A.

The result gives a reason to study what happens after codon 35. It does not prove a stable peptide. The later residues could matter during the end of translation or release. The downstream RNA itself could also affect an earlier pause. The [position of the pause](../pause/report.md) remains uncertain. Translation could also pause and then continue to completion.

## Could the final product enter a membrane?

We scored each consecutive group of 19 amino acids on the [Kyte and Doolittle scale](https://web.expasy.org/protscale/pscale/Hphob.Doolittle.html). High scores indicate a preference for an environment away from water. The highest mean was 3.34 at positions 11 to 29. Windows of 17 and 21 amino acids gave peaks at 12 to 28 and 12 to 32. This is compatible with a membrane segment. These limits describe the score windows only.

Only 13 amino acids follow the end of the 19-position window. A [ribosome exit tunnel](https://pmc.ncbi.nlm.nih.gov/articles/PMC9979854/) can hold about 40 amino acids. The segment is likely to remain largely inside the ribosome until near release. A model in which this segment already spans a membrane and acts on the pump at codon 35 is difficult to reconcile with this geometry. Insertion after release remains plausible. We have no measurement of insertion, orientation or cellular location.

## Which evidence would separate the explanations?

| Observation to seek | What it could establish | What it would leave open |
|---|---|---|
| A unique signal from the end of A in a released, intact product | The ribosome finished A and released it | Stability, location and function |
| A reproducible change in a cell that lacks A, reversed by supplying A from a separate RNA | Support for a product that can act away from its original RNA | Whether a second effect also occurs on the original RNA |
| A reproducible change limited to the original RNA and linked to a calibrated pause | Support for regulation during translation | A failure to restore the effect could reflect incorrect peptide amounts or location |
| A change in calcium transport with the pump and A isolated from other cellular signals | Direct evidence for a pump effect under the tested conditions | Whether that effect occurs in neurons |

The [DWORF study](https://pubmed.ncbi.nlm.nih.gov/34075877/) demonstrates a pump effect for a different peptide. A membrane segment alone cannot identify a binding partner. No direct result here links A to SERCA. The [existing spectrum search](../spectra/report.md) had no convincing A match. All nine initial candidates involved the beginning of A.

## Reproduce

Run `python3 tail.py` in this directory with Python 3.11 or later. It uses only the standard library. It reads the GRCh38 reference and the first five blocks in the saved UCSC hg38 100-way alignment. It uses the intact assembly list in [comparisons.csv](../../comparisons.csv). See the [reference methods and exclusions](../history/early.md). The comparison includes only ungapped alignments with a matching start and stop. This selection cannot establish how frequently the stop is preserved. Related species share ancestry. The counts are descriptive. No significance test or independent estimate of selection is implied.

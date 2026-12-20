# Could A or B cross a cell membrane?

**A has one strong candidate for a membrane anchor. The same test gives little support for an anchor in B.** A membrane anchor is a section of a protein that can hold it in a membrane. This calculation cannot tell us whether the cell makes either peptide.

## Test of amino acid order

A membrane contains a layer that repels water. We asked if amino acids that avoid water occur together more often than we would expect from the composition of each peptide. We used the [Kyte and Doolittle scale](https://web.expasy.org/protscale/pscale/Hphob.Doolittle.html). A higher score indicates a stronger tendency to avoid water.

| Human prediction | Highest mean score for 19 amino acids | Positions | Shuffled sequences with an equal or higher maximum |
|---|---:|---:|---:|
| A | 3.3368 | 11–29 | 12 of 10,000 |
| B | 0.2474 | 4–22 | 6,566 of 10,000 |

For each trial we kept the first amino acid and randomly changed the order of the others. We checked every possible group of 19 consecutive amino acids again. Thus each trial could find its strongest group anywhere. These counts measure the effect of order. They do not give the probability of membrane insertion.

All 38 other animal assemblies also gave the highest score for A at positions 11–29. With 17 or 21 amino acids, the best positions were 12–28 and 12–32 in all 39 assemblies. The sequences include only five different forms of A. For each form, 7 to 35 of 10,000 trials reached its maximum for 19 amino acids. These assemblies share ancestry. They give no independent confirmation of peptide production.

## Which end faces the cell interior?

The end with more lysine and arginine often faces the cytoplasm. Acidic amino acids can also affect this preference. See [Baker and colleagues](https://pubmed.ncbi.nlm.nih.gov/28738801/). Human A has one basic amino acid on each side of the proposed anchor. The first end has no aspartate or glutamate. The last end has three. The basic counts give a tie. The acidic counts give a possible preference for the first end to face the cytoplasm. Neither establishes the orientation.

This analysis cannot distinguish the outer cell membrane from internal membranes. It cannot show a folded helix or contact with a calcium pump. A measurement that identifies the intact peptide in a specific membrane fraction would test the location. An orientation measurement would still be necessary.

## Reproduction

Run `python3 check.py` in this directory. We used Python 3.13.5 with the standard library and random seed 772. A second run reproduced both files exactly.

- [Individual windows](windows.csv) use one-based inclusive positions. Ties favor the earliest start. N and C refer to the parts before and after the window. KR counts lysine and arginine. DE counts aspartate and glutamate.
- [Shuffle results](order.csv) have one row per distinct peptide. The human A sequence belongs to the group of 31 represented by allMis1.
- A uses the first five blocks in the saved UCSC GRCh38 alignment and the intact list in [comparisons.csv](../../comparisons.csv). The [earlier methods](../history/early.md) describe the exclusions. B uses the hg38 prediction in [frames.csv](../evolution/frames.csv). We did not assume the same B in other animals.
- This extends the [earlier human scan](../product/report.md) with comparative and shuffled controls. It uses the same source data.

# Can a human brain study detect small membrane proteins?

20 December 2026. We checked **111,456 peptide sequences** in a [study of seven human brain regions](https://pmc.ncbi.nlm.nih.gov/articles/PMC5894337/). We found fragments specific to **six of 14** known short proteins that cross a membrane once. The study could identify examples of this kind of protein. A missing result for a similar protein still leaves much uncertainty.

## What we counted

We chose proteins with independent evidence of their existence and RNA in a separate human brain atlas. One fragment means at least one different sequence specific to the protein. We could not verify how much of each protein the original samples contained.

| Length in amino acids | Annotated membrane segments | Proteins checked | One or more fragments | Two or more fragments |
|---|---|---:|---:|---:|
| 30 to 60 | One | 14 | 6 | 4 |
| 30 to 60 | None | 14 | 5 | 3 |
| 61 to 90 | One | 44 | 17 | 15 |
| 61 to 90 | None | 135 | 89 | 65 |

The closest size groups gave similar counts. Proteins without an annotated segment can still associate with a membrane. We also tested a narrower group of short proteins annotated in the cytoplasm or nucleus without mention of a membrane. Five of nine had a specific fragment. We found no consistent disadvantage for the shortest membrane group. Protein abundance and sample preparation can affect these counts.

The six positives were PIGBOS1, TOMM5, TOMM7, ATP5MJ, ATP5MK and NDUFB1. Only TOMM5 and NDUFB1 had a specific fragment that covered at least seven positions in the annotated membrane segment. This helps identify possible control fragments for a new search.

## What this means for A

The 42 amino acids of A could include a membrane anchor. The study used a standard protein catalogue. Neither the complete predicted A sequence nor its three expected fragments occurred in that catalogue. The complete pTUNAR sequence was also absent. A search limited to the catalogue could miss these products even if the samples contained them.

This is a new control study. It uses published peptide assignments. It does not repeat or validate the raw spectrum analysis in [E042](../../experiments/E042.md) or [E043](../../experiments/E043.md). We cannot interpret six of 14 as a detection probability for A. Detecting one piece also cannot establish that an intact product survives.

[Plan](PLAN.md) · [Methods](METHODS.md) · [All controls](controls.csv) · [Observed matches](matches.csv) · [A fragments](target.csv) · [Summary](summary.csv)

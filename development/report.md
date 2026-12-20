# LINC03112 RNA during nerve cell development

Each stage has two samples. Each sample has the same weight in the stage average. The tables give counts per 100 million reads for humans and per 100 million read pairs for mice. Compare stages within each species.

## Main results

Both species have more recipe matches in neural precursors than in stem cells. The mouse average then decreases. The human average stays high. Two samples per stage cannot establish the exact timing of a peak.

In humans, the recipe and the shared section increase together. Relative to stem cells, the increases are 4.6 and 5.2 times in precursors. They are 5.9 and 5.7 times in neurons. Only five stem cell reads match the recipe. Four reads cover the expected RNA join with at least 12 letters on each side. Three are from precursor sample 2. One is from neuron sample 1. The join alone cannot confirm the entire recipe on the same molecule.

## Human cells

The shared section is 1,264 letters long. All five RefSeq models in the region include this section. Some other known versions omit all or part of it. The recipe has only 129 letters. Compare the change in each section across stages. The ratio of the two counts is not a percentage of RNA molecules.

| Stage | Sample | Recipe hits | Shared hits | Recipe rate | Shared rate | Recipe hits per 100 shared hits |
|---|---|---:|---:|---:|---:|---:|
| Stem cells | SRR5680915 | 2 | 19 | 1.62 | 15.35 | 10.5 |
| Stem cells | SRR5680916 | 3 | 26 | 2.92 | 25.30 | 11.5 |
| Neural precursors | SRR5680919 | 26 | 261 | 9.61 | 96.47 | 10.0 |
| Neural precursors | SRR5680920 | 89 | 933 | 11.03 | 115.63 | 9.5 |
| Neurons | SRR5680923 | 70 | 564 | 17.03 | 137.19 | 12.4 |
| Neurons | SRR5680924 | 35 | 343 | 9.67 | 94.80 | 10.2 |

The main test uses exact matches of at least 21 letters in the RNA direction. The shared section is on human chromosome X at 2,566,029–2,567,292. The recipe is at 2,584,026–2,584,154. The coordinates refer to GRCh38. The X and Y copies can give identical matches.

## Mouse cells

The search started with the predicted human and rat peptides. Overlapping RNA reads from precursor sample 2 gave a candidate sequence. The mouse genome independently confirms the 126 coding letters and the three stop letters. Precursor sample 1 was separate from this search.

| Stage | Sample | Hits at 30 letters | Rate at 30 letters | Rate at 40 letters | Rate with both ends in the region |
|---|---|---:|---:|---:|---:|
| Stem cells | SRR5339940 | 0 | 0.00 | 0.00 | 0.0 |
| Stem cells | SRR5339941 | 1 | 2.25 | 2.25 | 2.25 |
| Neural precursors | SRR5339942 | 8 | 9.04 | 9.04 | 5.65 |
| Neural precursors | SRR5339943 | 19 | 42.71 | 40.46 | 29.22 |
| Neurons | SRR5339944 | 1 | 1.63 | 1.63 | 1.63 |
| Neurons | SRR5339945 | 7 | 15.73 | 13.48 | 4.49 |

Each pair counts once. The main test requires at least 30 consecutive letters from the 129-letter sequence on either end. A separate check requires a 21-letter match and both complete ends within 1,500 letters of the start. A 22-letter section also occurs on chromosome 15 at 88,906,901–88,906,922. This explains many short matches in neuron samples.

## Additional checks

The human results still show an increase in both sections with a 30-letter minimum and with duplicate sequences counted once. A stricter check kept only reads with a visible adapter. It removed the first three letters and the ten letters before the adapter. This gave a larger increase for the recipe, but only two recipe matches remained in stem cells. The estimated change in the proportion depends on the counting method.

The mouse precursor average stays highest with a 40-letter minimum and with both ends in the region. Only one stem cell pair passes the 30-letter test. The exact size of the increase is uncertain.

## Limits

These data measure relative RNA amounts. They cannot show how fast a cell makes or removes RNA. Short reads rarely connect the two human sections. The mouse sequence match does not establish the full RNA structure. These tests cannot establish peptide production, ribosome pausing or calcium pump activity.

## Sources

- [Human RNA study GSE100007](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE100007)
- [Mouse RNA study GSE96107](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96107)
- [Mouse chromosome 7 sequence](https://www.ncbi.nlm.nih.gov/nuccore/OZ077248.1?from=492541&to=492669)
- [Mouse reference genome GCA_964188535.1](https://hgdownload.soe.ucsc.edu/hubs/GCA/964/188/535/GCA_964188535.1/)
- [Human gene proposal](https://conjectures.claude.com/genome-gazing/25)

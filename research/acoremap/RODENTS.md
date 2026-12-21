# E117 · What changes when we include rat and mouse?

Both alignments in [E073](../kozak_mammals/coverage.csv) lacked the block of DNA that anchors A for mouse and rat. Neither species entered the main comparison. Direct checks in [E067](../animalstarts/sequences.csv) found complete predictions in both species.

| Reference | Human matches out of 42 | Human matches in 19–37 | Changes in 19–37 |
|---|---:|---:|---|
| [Mouse C57BL/6J, chromosome 7](https://www.ncbi.nlm.nih.gov/nuccore/OZ077248.1?from=492541&to=492669) | 39 | 19 | None |
| [Rat rn7, chromosome 20](https://genome.ucsc.edu/cgi-bin/hgTracks?db=rn7&position=chr20%3A54423437-54423565) | 36 | 18 | V36A |
| [Snowshoe hare](HARE.md) | 33 | 16 | F19L, I21L, V36A |

V36A means that position 36 specifies alanine instead of the human valine. The hare and rat share this difference. The mouse has the human valine. The two rodents in E067 and E075 use the same reference intervals. We counted each once.

| Comparison | Exact matches in 19–37 | Genera | Weighted differences in 19–37 | Weighted differences elsewhere |
|---|---:|---:|---:|---:|
| Main aligned panel | 322/323 | 162 | 0.0975% | 1.3094% |
| Add rat and mouse | 323/325 | 164 | 0.1284% | 1.5152% |

The helix test gave no clear signal after adding the rodents. In 13,393 of 25,000 random orders, the pattern was at least as strong. The direct references help to check the sampling choice. They cannot recover all animals with missing alignments.

## Other earlier records

[Earlier references](other_records.csv) lists all nonhuman records checked here. Rows can be different copies of the same region or different versions of the same genome. [Rodent counts](rodents.csv) includes only the two additions above.

- All 24 nonhuman [E074](../kozak_apes/README.md) primate records matched their E073 species for the predicted chain. Several records come from the same species.
- The older dog record canFam3 used in [E098](../pondaudit/TAIL.md) predicts R34L and D35Y. It was also the selected dog record in E073. The E073 records canFam4, canFam5 and HLcanLupDin1 all have the human amino acids at these positions. So does ROS_Cfam_1.0 in [E075](../kozak_outgroups/README.md). We cannot establish the origin of the difference. The dog is outside the main sample because E098 already included it.
- The remaining direct E075 records outside the 323 species include the cat, the naked mole-rat, the opossum, the Tasmanian devil, the wallaby and the platypus. They match positions 19–37. Several were already in E098.
- The chicken and both zebrafish sites in E067 match all 19 positions. The two zebrafish copies represent one species. All 23 earlier E098 nonmammal records and all three [E099](../pondfish/README.md) cartilaginous fish records match the interval. These earlier comparisons use some of the same species.
- Both sea lamprey sites and the Atlantic hagfish site in [E105](../adeep/README.md) motivated the interval. We kept them separate. We compared the 42 aligned positions for the lamprey sequence with an extra initial methionine.

The count of 322 out of 323 applies only to the selected mammal references. Other records show why a missing alignment cannot establish that A is absent.

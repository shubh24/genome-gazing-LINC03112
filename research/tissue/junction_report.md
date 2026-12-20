# Brain and skin use different RNA joins

The same RNA join occurs in both tissues. Other joins to the same last exon are much more common in skin. We checked all negative-strand joins that start at X position 2,567,293 in the [GTEx Snaptron index](https://snaptron.cs.jhu.edu/gtexv2/snaptron?regions=chrX:2567293-2567294). The counts for the join ending at 2,583,843 match junction.tsv exactly.

| Tissue compared with cortex | Paired donors | Median total join rate in cortex | Median total join rate in skin | Donors with more total joins in skin |
|---|---:|---:|---:|---:|
| Covered skin | 198 | 8.38 | 13.58 | 137 |
| Lower-leg skin | 231 | 8.46 | 11.74 | 148 |

Rates are per 100 million reads. The alternative joins ending at 2,609,105 and 2,570,010 have median rates of 5.07 and 2.50 in covered skin. Both medians are zero in paired cortex.

For a separate comparison we required at least five combined join reads per sample. We divided the recipe-associated join count by all join counts at that site. We then took the median per donor and tissue.

| Tissue | Paired donors | Median share in cortex | Median share in skin | Higher in cortex |
|---|---:|---:|---:|---:|
| Covered skin | 123 | 93.8% | 37.5% | 119 |
| Lower-leg skin | 143 | 94.5% | 27.3% | 140 |

With RNA integrity scores of at least 7, the shares are higher in cortex for all 13 and 21 remaining pairs. The total join rate difference is less consistent in this smaller group. Donors can occur in both comparisons. Differences in cell composition and sample quality remain possible. The marker cannot show whether the RNA contains the entire recipe. Total joins at one site do not measure all RNA from this gene. The data cannot show how RNA changes during development.

Run python3 compare_junctions.py in this directory to regenerate junction_comparison.csv from nearby.tsv, junction.tsv and samples.tsv.

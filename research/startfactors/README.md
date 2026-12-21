# Which proteins could affect the start of LINC03112 RNA?

20 December 2026. Exploratory analysis of public data. See the [plan](PLAN.md), [methods](METHODS.md) and [combined results](combined.csv).

**MXI1 is a candidate for further study. Changes in cell division could explain much of the evidence.** We found no proof that MXI1 controls which version of LINC03112 the cell makes.

## The screen

We asked whether RNA for proteins found near LINC03112 changed when cells used a different RNA start. We included 5 proteins from neural cells, 8 from stem cells and 2 from earlier tests. We added four markers of cell state. The [candidate list](genes.csv) uses human reference genes.

A short sequence at the beginning of an RNA molecule is called a tag. In [the earlier FANTOM5 test](../synthesis/README.md), one cell line had enough tags for a comparison of two LINC03112 starts. We measured tags near the start of each candidate gene in the same samples. We also checked whole-gene RNA in two other studies. We compared neural precursors with neurons in those studies. The three studies did not use identical stages.

| Protein with a neural cell peak | Change in tags from day 6 to day 12 in the three repeats of line L2 | Groups with the same direction in GSE67528 | Groups with the same direction in GSE106589 |
|---|---|---:|---:|
| MXI1 | Up in all three | 12 of 12 | 15 of 18 |
| CTCF | Down in all three | 12 of 12 | 18 of 18 |
| EZH2 | Down in all three | 12 of 12 | 18 of 18 |
| RAD21 | Down in all three | 9 of 12 | 18 of 18 |
| SMC3 | Down in all three | 12 of 12 | 18 of 18 |

Of the 15 candidates, only MXI1 increased in all three repeats and at least two thirds of groups in each other study. Six decreased by this rule, including RNF2 and KDM2B. A decrease could also be relevant if a protein limits use of the first RNA section.

- In line L2, the increase in MXI1 tags was [4.85, 6.76 and 5.02 times](cage.csv). In [all four lines](followup.csv), 11 of 12 repeat pairs showed an increase. Each line had its highest median on day 12. Only L2 had enough data for LINC03112. The other three lines help check the timing of MXI1 alone.
- Median whole-gene MXI1 RNA changes were [2.22 and 1.28 times](stage.csv) in the two groups of paired samples. The two experiments used 117 runs from earlier analyses.
- In the [existing atlas counts](../brake/atlas.csv), MXI1 RNA increased at each step in all three stocks. Pooled values were 5.17, 10.62 and 14.34 per million on days 0, 4 and 30. These stocks came from the same donor as the [3% to 79% result](../longreads/report.md). These observations are related.

## Where did researchers detect MXI1 on DNA?

The [ENCODE experiment](https://www.encodeproject.org/experiments/ENCSR934NHU/) measured DNA associated with MXI1 in human neural cells derived from H1. It used two biological repeats from the same genetic background. This was a separate cell system from the RNA studies. A peak is a region with more signal than the background.

| RNA start in FANTOM5 | Position on chromosome X | Distance to nearest peak edge | Distance to the strongest point of that peak |
|---|---:|---:|---:|
| Long model with the 129 letters | 2,584,611 | 204 | 504 |
| Nearby start before both possible recipes | 2,584,329 | 486 | 786 |
| Other model without the 129 letters | 2,609,167 | 23,550 | 23,849 |

Distances are in DNA bases. The first two rows refer to the same peak. No peak covers any of the three marked bases in the main file. [Checks of the original files](binding.csv) placed a peak edge 202 to 204 bases from the long start under three processing rules. The two repeats are inputs to those files. They do not constitute three independent tests. A nearby peak cannot identify the gene that the protein regulates.

## Could general development explain this?

Yes. When cells develop into neurons, many genes change together. Of 16,719 other expressed genes, [5,073](background.csv) increased in at least two thirds of groups in both studies. In a [stricter comparison](specificity.csv), 2,060 of 16,519 genes increased in at least as many groups as MXI1.

We asked whether a larger rise in MXI1 RNA accompanied a larger increase in coverage over the 129 letters relative to a shared RNA section. Coverage indicates how much sequence data we have over a region. We used a rank correlation. A value near 1 means that large changes tended to occur together. A value near zero means that there was little relation between the ranks.

| Comparison | 12 donors | 18 groups |
|---|---:|---:|
| MXI1 and relative coverage | 0.70 | 0.29 |
| Same comparison after adjustment for the cell division marker MKI67 | 0.11 | 0.39 |
| MXI1 and the change in the fraction of RNA joins linked to the recipe | 0.29 | 0.18 |

None of the [15 candidate associations](association.csv) passed the 5% test after correction within each study and measure. The [marker checks](sensitivity.csv) were additional calculations after selection of MXI1. The large change in the first result after adjustment makes a direct explanation less certain. Adjustment cannot prove what caused either change.

## Separate test of reduced MXI1

We checked [an ENCODE experiment](https://www.encodeproject.org/experiments/ENCSR631RKH/) in K562 cells. These are blood cancer cells. They can differ from neural cells. Researchers used a small RNA to reduce MXI1. The two treated samples had MXI1 RNA values of 6.30 and 4.39 transcripts per million. The two control values were 10.23 and 8.46.

**This test could not measure an effect on the recipe.** In the [ENCODE tracks](knockdown.csv), both controls and one treated sample had no signal over the 129 letters. A [second calculation on the same four runs](depth.csv) found 0 and 81 aligned bases in treated samples and zero in both controls. None reached the minimum of 645 aligned bases. The shared region had reads in every sample. We cannot tell whether a reduction in MXI1 changes use of either RNA start.

## Decision

Keep MXI1 as a lead. Look for a neural cell study that changes MXI1 and measures both RNA starts before large changes in cell division. Require sufficient signal at both starts in controls. Compare the activity of each start with complete RNA molecules and the shared section. If both starts change together, the result will weaken a selective effect.

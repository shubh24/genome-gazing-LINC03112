# Do neurons make more LINC03112 RNA or keep it longer?

20 December 2026. **RNA with the first section of interest becomes more abundant compared with a section that the cell usually removes.** Most of the increase also occurs elsewhere in the RNA. Our results do not tell us how long the molecules last.

## Can we measure RNA lifetime directly?

[One study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE212990) labelled new RNA in human stem cells and neural precursors. A [related study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE191168) included human neurons. Both used RATE-seq, a method that tracks newly made RNA over time. They measured RNA near its final end. See the [study description](https://pmc.ncbi.nlm.nih.gov/articles/PMC10002768/).

We checked [eight public tables](rates.csv). Each study listed 17,226 genes and 207,316 measurement regions at RNA ends. We found GAPDH and XG in all eight tables. We found no entry for LINC03112. No measurement region overlapped the final section shared by the two [RNA models](../longreads/report.md). One unassigned region inside the gene was in a section that both models remove. It cannot supply the missing measurement. The two studies used the same list of sites. This is one coverage problem.

Even a measurement of the shared end would combine both versions. The absence of a measurement does not mean that the cells lacked LINC03112. We could not estimate a production rate or a lifetime from these tables.

## What can we learn from the sections that cells remove?

A cell usually removes an internal RNA section called an intron. Then it joins the sections it keeps. A join is evidence of processing. A read inside an intron can come from RNA that is still being made or processed. It can also come from RNA that retains the intron.

We compared neural precursors with neurons in the same groups as [E055](../../experiments/E055.md). We used 12,802 bases of the intron common to both RNA models. We excluded annotated retained sections and other genes. We measured the 129 letters called A, the next 169 letters and the final section common to both models.

| Median change from precursors to neurons | [GSE67528](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE67528) | [GSE106589](https://pmc.ncbi.nlm.nih.gov/articles/PMC5738408/) |
|---|---:|---:|
| Number of matched groups | 12 donors | 18 groups |
| A per total aligned bases, as in E055 | 2.20 times | 2.20 times |
| Local intron per total aligned bases | 1.38 times | 1.12 times |
| All introns in the library per total aligned bases | 1.39 times | 1.14 times |
| Local intron as a share of all introns | 0.86 times | 1.08 times |
| A relative to the local intron | 1.52 times | 1.70 times |
| Next 169 letters relative to the local intron | 1.54 times | 1.60 times |
| Shared final section relative to the local intron | 1.45 times | 1.27 times |

We divided the signals within each sample group before we calculated the change and the median. Thus the division of two medians can give a different answer. The two A results of 2.20 are rounded.

**The library check changed our interpretation.** Both halves of the local intron had an increase in median coverage in both studies. But the intron signal across the whole library also increased. As a fraction of all intron measurements, the local signal rose in only 4 of 12 donors and 11 of 18 groups. Thus we have no consistent evidence for a specific increase in production at this gene from this measure.

Relative to the local intron, A increased in 11 of 12 donors and 17 of 18 groups. The shared final section increased in 10 of 12 and 15 of 18. The next 169 letters increased in 10 of 12 and 16 of 18. The effect includes other sections of the RNA. See the [regional comparisons](changes.csv) and [library checks](controls.csv).

### Does the join show the same pattern?

We checked the join from the first section associated with A to the final section. We required five or more reads across this join at each stage.

| Change in join counts relative to the local intron | GSE67528 | GSE106589 |
|---|---:|---:|
| Groups with enough reads | 10 of 12 | 16 of 18 |
| Groups with an increase | 7 of 10 | 13 of 16 |
| Median change | 1.53 times | 1.78 times |
| Median change after comparison with all joins and introns in each library | 2.43 times | 2.20 times |

With the library comparison, the ratio rose in 9 of 10 and 14 of 16 groups. Among reads for the alternative join, only 1 of 12 and 12 of 18 groups passed the same count rule. The alternative join gives too little information for a direct comparison across the two studies. A read over the first join can come from a shorter RNA without A.

### Does the pattern hold at other stages?

In GSE67528, from stem cells to neurons, all 12 donors had an increase in A relative to the local intron. The median was 1.81 times. For the shared final section it was 1.75 times. In the separate [GSE61476](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE61476) three-dimensional cultures, the ratio of A to the local intron fell in 11 of 12 groups from day 11 to day 31. The median was 0.73 times. These days are not the same stages as in the two studies above.

## What remains open?

A higher amount of joined RNA relative to the intron can result from changes in processing, retention, RNA lifetime or the choice of the first section. It can also reflect cell mixture or how the researchers prepared the samples. This test cannot determine which process changed. A change in production at one start could occur with a decrease at another start.

The most useful direct test would track newly labelled RNA through time at both stages. It would need to identify both the first section and the downstream join. The existing [FANTOM5 result](../../experiments/E054.md) measures RNA beginnings. The end tables analysed here cannot connect those beginnings to complete molecules.

[Decision rules](PLAN.md) · [Methods and reproduction](METHODS.md) · [Library totals](library.csv) · [Regional totals](totals.csv)

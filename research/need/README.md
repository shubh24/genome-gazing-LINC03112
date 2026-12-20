# When does the RNA signal rise in human brain organoids?

**We found an early peak in this culture system. The data cannot establish that neurons need this sequence.**

[Mariani and colleagues](https://pmc.ncbi.nlm.nih.gov/articles/PMC4519016/) grew three-dimensional neural cultures from four families. The method uses a neural rosette stage. It does not report forced NGN2 induction as in the [original atlas](https://pmc.ncbi.nlm.nih.gov/articles/PMC13534637/). Cells can still produce their own NGN2. These organoids contain several types of cells. The study includes people with autism and their relatives. The 12 donor groups are related.

[The public series GSE61476](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE61476) starts at day 0 of terminal differentiation. The cells at this point have already formed neural structures. Day 11 includes many dividing neural precursors. Day 31 includes more developed neurons. Those days cannot be equated with the days in the original atlas.

## New comparison of the intermediate stage

We used the same SRP047194 coverage data as the [earlier analysis](../neural/coverage_comparison.csv). The earlier comparison used only days 0 and 31. We paired stages by donor. For the five donor groups with all three days the median signal over the 129 letters went from **0.81 to 10.21 to 4.53**. All five had their highest value on day 11. All five ended above their starting value.

| Interval | Donor groups | More signal over the 129 letters | More signal over the shared region | Higher ratio of the two signals |
|---|---:|---:|---:|---:|
| Day 0 to 11 | 5 | 5 | 5 | 4 |
| Day 11 to 31 | 12 | 0 | 0 | 4 |
| Day 0 to 31 | 5 | 5 | 5 | 4 |

The median of the 12 ratios of day 31 to day 11 was 0.405 over the 129 letters. The shared region also fell in all 12 groups. After division by shared coverage, the relative signal fell in 8 of 12 groups. A shorter shared region gave the same count. See [paired results](organoids.csv).

The association could reflect a temporary increase in precursors, a change in the mixture of cells, or changes in RNA stability. The data weaken the idea that this signal must increase continuously as neurons mature. They cannot measure the proportion of complete RNA versions, the effect of removing the sequence, or peptide production. These data do not replicate the 3% to 79% result.

## Check of the sample count

We included all 48 indexed runs, with 6, 21 and 21 runs at the three stages. The paper reports 45 samples. We did not establish which records account for the difference. We tested all 17,296 ways to omit three runs. In every combination, at least 9 donor groups showed a decline from day 11 to day 31. At most two groups showed an increase. Some exclusions removed all data for one stage in a group. This check cannot recover the authors' sample selection. See [sensitivity results](sensitivity.csv).

## Is the sequence necessary?

A targeted literature search on 20 December 2026 found no direct neuronal loss-of-function result for LINC03112. We searched LINC03112, LOC101928092 and ENSG00000289007 with terms for deletion, knockdown, knockout and neuronal development. See the [gene identifiers](https://www.ncbi.nlm.nih.gov/gene/101928092). A [report of insertions in a cancer study](https://www.nature.com/articles/s41598-021-04208-5) cannot establish loss of these 129 letters or effects on neurons. The organoid paper tested FOXG1. It did not test whether cells require LINC03112. This search can miss results in large supplementary tables.

The next useful evidence would compare the same cell type across stages. Look for existing measurements of cell survival, division or maturation after loss of this sequence. Check whether the RNA, nearby genes and both reading frames change together. A change after loss of the whole gene cannot identify which part has a function.

## Reproduction

Use the [human coverage instructions](../../docs/REPRODUCE.md) through coverage.py. Then run `python3 compare.py` from this folder with Python 3.11 or later. An optional argument specifies the directory with coverage_runs.csv and coverage_units.csv. These local input tables contain donor labels. The output files contain aggregate counts only.

The coverage calculation adds X and Y base counts across runs for each donor and stage. It divides the sum by the length of each region and the total aligned bases in billions. It does not distinguish strands. The ratio uses the 129-letter region divided by the shared region. Medians use equal weights for donor groups. The exclusion check repeats the calculation from run totals. A pair requires data at both stages.

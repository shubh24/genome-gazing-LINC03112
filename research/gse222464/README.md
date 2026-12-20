# What happens to the 129 bases in newborn mice?

**We found the complete 129-base sequence in all 18 samples. Neither change gave a large, consistent increase in the RNA signal.**

The [original study](https://www.nature.com/articles/s41467-023-42322-2) changed two genes in separate groups of mice. The 129 bases remained in the DNA. We asked if either change increased the amount of RNA with the mouse version of those bases.

We searched the raw RNA reads from [GSE222464](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE222464). A read pair contains two short sequences from one fragment. Our first test counts pairs with at least 30 consecutive matching bases. We adjusted each count to the same number of read pairs. Each sample has equal weight in its group.

![Individual library rates for each experiment](rates.svg)

## What changed?

| Change | Source | Samples per group | Control rate | Mutant rate | Change in average |
|---|---|---:|---:|---:|---:|
| RNF2 loss in selected cells | Hippocampus | 2 | 403.2 | 373.8 | −7.3% |
| KDM2B DNA binding region removed | Hippocampus | 3 | 541.8 | 493.5 | −8.9% |
| KDM2B DNA binding region removed | Cortex | 2 | 552.2 | 569.3 | +3.1% |
| KDM2B DNA binding region removed | Cultured precursors | 2 | 850.6 | 967.7 | +13.8% |

Rates are matches per 100 million read pairs. Compare the two rates in the same row. The hippocampus and cortex are two brain regions. The researchers grew the precursor cells from newborn hippocampus.

**RNF2.** The [RNA check](../mouse_rnf2/README.md) found 250 pairs with the expected change in the two mutant samples and none in the controls. The change connects exon 2 directly to exon 5. Our target remained easy to detect. One later section had a 67% higher mean rate. One control had unusually few matches there. This result needs more samples and does not establish a change in RNA structure.

**KDM2B in the hippocampus.** The [RNA check](../mouse_kdm2b/README.md) found 119 pairs that skipped exon 13 in mutants and six in controls. Two mutant samples had fewer target matches per 100 million pairs than any control. The third had more than any control. The mean rate over the middle section also fell by about 8%.

**KDM2B in the cortex.** Pairs that skipped exon 13 rose from two to 122. The mean target rate changed little. The rate for full matches fell by 30%. This comparison has 54 control and 33 mutant pairs with full matches. The 90-base test gave almost identical group means.

**KDM2B in cultured precursors.** No pair in either mutant culture matched the tested joins that include exon 13 of Kdm2b. The controls had 157 and 129 such pairs. Both mutant cultures still had full matches to our 129 bases. The two mutant rates for the 30-base test were 890 and 1,045. Both were between the two control rates of 639 and 1,063. The middle section rose by 15% and a later section rose by 9%. This pattern could reflect a general increase in RNA from this site. It gives little evidence for a specific increase in use of the 129 bases.

## Does the result depend on how we count?

We repeated the comparison with stricter requirements. The table gives the mutant rate divided by the control rate. A value of 1 means that the group means were equal.

| Change and source | At least 30 bases | At least 90 bases | All 129 bases | 30 bases and a first join | Median across 100 fixed sections |
|---|---:|---:|---:|---:|---:|
| RNF2, hippocampus | 0.93 | 1.01 | 1.09 | 0.85 | 0.95 |
| KDM2B, hippocampus | 0.91 | 1.02 | 1.22 | 0.81 | 0.95 |
| KDM2B, cortex | 1.03 | 1.00 | 0.70 | 1.10 | 1.04 |
| KDM2B, cultured precursors | 1.14 | 1.16 | 1.34 | 1.15 | 1.18 |

The full match must fit inside one 150-base read. Only 22 starting positions in that read can fit all 129 bases. A short match can occur in many more positions. In the RNF2 comparison, just 29 control pairs and 33 mutant pairs had a full match. A difference in how RNA fragments start and end can affect this test.

The first join connects two sections of the RNA. For this table, we required 21 exact bases on each side of the join. We made this check because a shorter sequence matched two locations. We also compared each possible 30-base section with the same section in controls. All 100 sections had higher mean rates in the mutant cultures. These sections share bases, read pairs and samples. The two control cultures still differ widely.

## What can we conclude?

A simple explanation would be that either protein normally limits RNA with these 129 bases. Removing that restriction should give a large, repeatable increase. The two hippocampus comparisons do not show that pattern. A smaller effect, an earlier effect or an effect in a specific kind of cell remains possible. The study found changes in the mix of cells in the Kdm2b mutant hippocampus.

The [earlier human experiment](../brake/README.md) withdrew RNF2 in stem cells that also lacked functional RING1. This mouse experiment changed Rnf2 alone in one cell lineage. It measured tissue at birth. The two experiments address different conditions.

These short reads measure RNA present in each sample. They cannot distinguish faster production from slower removal. A complete match to 129 bases is still only a part of the RNA. We cannot calculate the [human 3% to 79% measure](../longreads/report.md) from these mouse data. We also cannot tell whether a ribosome makes a stable peptide. The next useful comparison would use full RNA sequences from the same cell type and developmental stage with and without the change.

## Data and checks

All 18 archive sizes and MD5 checksums matched the NCBI records. We searched all 423,465,715 pairs. We excluded no sample. The first search retained 52,486 candidate pairs. Of these, 2,523 had at least 30 target bases in a row. We found 367 pairs with all 129 bases in one read. In 185 of those pairs, we also found the first join with at least 21 bases on each side. Every sample had at least one such pair. A second search method confirmed the target counts in the saved candidates.

No detected local join crossed the target. Some joins start farther downstream and have no target match in the same pair. The reads may simply start too late to reach the target. They do not establish a version that lacks the 129 bases.

- [Run counts](counts.csv) and [all comparisons](summary.csv) include the results with longer matches, different regions and one sample omitted at a time.
- [Fixed sections](windows.csv) and [sample counts](window_counts.csv) show how the result varies along the target.
- [RNF2 joins](../mouse_rnf2/local_joins.csv) and [KDM2B joins](../mouse_kdm2b/local_joins.csv) show the connections within the local RNA.
- [Methods and commands](METHODS.md) describe the sample labels, checksums, search rules, software, limits and source files.

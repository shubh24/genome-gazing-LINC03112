# E108 · Calcium pump RNA during human neural development

[Pond's H2](https://spond.github.io/CV.js/blog/2026-12-18-linc03112-microprotein-conjecture-25.html) suggests a possible role for calcium pumps. We tested whether RNA from the four ATP2B genes increased with RNA over the 129 bases of A. We included ATP2A2 for comparison.

**All five pump genes reached 1 transcript per million (TPM) in all 12 neuron cultures grouped by donor.** ATP2B2 and ATP2B3 were below that level in every stem cell group. ATP2A2 RNA was abundant at all three stages.

| Gene | Stem cells | Precursors | Neurons | Donors with an increase | Correlation with A |
|---|---:|---:|---:|---:|---:|
| ATP2A2 | 160.33 | 120.35 | 131.98 | 2/12 | −0.48 |
| ATP2B1 | 28.05 | 62.00 | 46.31 | 11/12 | −0.18 |
| ATP2B2 | 0.47 | 1.98 | 15.06 | 12/12 | −0.08 |
| ATP2B3 | 0.12 | 0.51 | 4.09 | 12/12 | +0.01 |
| ATP2B4 | 21.65 | 59.09 | 111.50 | 12/12 | −0.10 |

The first three columns show the median TPM across donors. The last two compare stem cells with neurons. RNA coverage over A increased in all 12 donors. Median coverage went from 0.72 to 0.96 to 2.17 in normalized coverage units. The size of the increase in A did not reliably predict the size of the increase in any ATP2B gene. Many other genes increased in all donors. In groups of 200 genes with similar initial expression to ATP2B2, ATP2B3 and ATP2B4, respectively 72, 74 and 87 did so.

**The strongest positive correlations appeared early.** From stem cells to precursors the donor changes for ATP2B2 and ATP2B3 correlated with A at 0.76 and 0.71. Only 6 and 5 of their 200 comparison genes, respectively, had correlations that high. From precursors to neurons these correlations were 0.50 and −0.10.

We then checked whether the early result was specific to A. The shared region of LINC03112 gave similar correlations of 0.79 and 0.72. The ratio of coverage over A to shared coverage gave 0.76 and 0.77. This ratio cannot identify complete RNA versions. Repeat the early comparison in independent cultures before drawing conclusions about timing.

## Method and limits

We reused [GSE67528](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE67528) from E014 and E045. The 63 libraries cover 21 samples per stage across 12 matched donors. We averaged [gene](https://www.ncbi.nlm.nih.gov/gene/?term=488%2C490%2C491%2C492%2C493%2C101928092) TPM for each donor and stage. We pooled [coverage](../neural/report.md) across the same samples, then divided by region length and by billions of aligned bases. We used 129 bases for A and 1,264 for the shared region. The measure combines both sex chromosomes and does not resolve strand.

For each donor, subtract the earlier log2(1 + value) from the later one. Compare changes across donors by Spearman rank correlation. For each pump and interval, select the 200 other genes closest in log2(1 + initial median TPM). Exclude all six target genes. Break ties by numeric gene ID. Exclude constant changes from the correlation count. These descriptive comparisons can reuse genes and do not correct for multiple tests. We added the shared region, ratio and one-donor omission checks after the first comparison.

Bulk RNA cannot show whether the same cells made both RNAs, whether the peptide was present, or whether it binds or regulates any pump.

## Reproduce

See the [plan](PLAN.md), [levels](stages.csv), [changes](change.csv), [comparison genes](background.csv) and [specificity checks](specificity.csv). Run `python3 check.py` here for the offline checks.

To repeat the calculation, generate `../neural/coverage_runs.csv` with the [coverage instructions](../../docs/REPRODUCE.md). Use the [GSE67528 download commands](../neuralreg/README.md#reproduce) for `tpm.gz` and `aliases.tsv` in a temporary directory named by `$d`. Then run the following here with Python 3.12 or later.

```sh
python3 compare.py "$d" ../neural/coverage_runs.csv
python3 check.py
```

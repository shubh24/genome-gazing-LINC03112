# Side analyses of age and cell fractions

## Does RNA fall as neurons mature?

In [GSE100007](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE100007), the [cytoplasmic RNA values](cytoplasm.csv) for gene 101928092 were 0.90 and 1.02 transcripts per million in stem cells. They were 4.61 and 4.40 in precursors, 4.03 and 6.02 on day 14, and 3.13 and 5.47 on day 50. The late values overlap. A decline in ribosome footprints alone cannot establish a decline in RNA production.

The [fraction table](fractions.csv) counts the marker join per 100 million sequencing spots. The table below gives the arithmetic mean of available runs. Missing runs do not count as zero.

| RNA fraction | Day 14 | Day 50 | Runs at each time |
|---|---:|---:|---|
| Cytoplasm | 36.26 | 28.95 | 1, 2 |
| One ribosome | 68.48 | 43.65 | 2, 1 |
| Low polysome | 131.53 | 103.37 | 2, 2 |
| High polysome | 31.31 | 39.03 | 2, 2 |

The directions differ. These data cannot identify a reading frame, a pause or a stable peptide. The fractions have different library compositions. The rates are not percentages of the same pool.

## Does age matter?

The [GTEx results](age.csv) show lower median marker rates in older donors. In the 20–49 and 70–79 age groups the cortex rates were 8.53 and 5.21 per 100 million reads. The hippocampus rates were 3.88 and 1.80. The cerebellum rates were 6.92 and 4.73. Only 14 or 15 older donors contributed per region. These are different people. Tissue composition, RNA quality and sample handling can change the rates. This comparison cannot show how one person's brain changes with age.

## Leads for later analysis

The animal side discussion identified [ERP111066](https://www.ebi.ac.uk/ena/browser/view/ERP111066) and its [study](https://pmc.ncbi.nlm.nih.gov/articles/PMC7116861/). Check macaque RNA runs ERR2812367–69 against ribosome runs ERR2812364–66. Verify tissue and sample identity before pairing. Other leads include a [macaque age study](https://pmc.ncbi.nlm.nih.gov/articles/PMC6883628/) and a [human brain study](https://pubmed.ncbi.nlm.nih.gov/36171426/). We did not complete these age comparisons. See the [methods](../../docs/REPRODUCE.md) for the completed calculations.

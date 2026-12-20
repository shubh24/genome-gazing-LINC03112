# Does the early increase occur inside the nucleus?

**Yes for the whole gene. We cannot tell for the 129 letters.** The nucleus contains new RNA and older RNA. Its RNA levels depend on production, processing, transport and removal.

We reanalyzed [GSE100007](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE100007). This is the study used for the [earlier cell fraction comparison](../context/README.md). It differs from the one-donor long-read atlas. If only the lifetime of RNA outside the nucleus changed, we would expect little change inside it, with other factors fixed.

| Stage | Nuclear gene TPM | Cytoplasmic gene TPM | Nuclear coverage of 129 letters | Cytoplasmic coverage of 129 letters |
|---|---:|---:|---:|---:|
| Stem cells | 0.378 | 0.956 | 0 | 0.139 |
| Neural precursors | 2.465 | 4.505 | 0 | 0.939 |
| Day 14 neurons | 1.841 | 5.022 | 0.358 | 1.027 |
| Day 50 neurons | 2.356 | 4.299 | 0.306 | 0.991 |

Gene RNA increased 6.52 times in nuclei and 4.71 times in cytoplasm from stem cells to precursors. Both replicate labels showed increases. This weakens an explanation based only on longer RNA lifetime outside the nucleus for the gene as a whole. Compare stages within each fraction. Different library compositions prevent a direct estimate of molecular movement.

The nuclear signal over the shared section also increased. Neither precursor nucleus sample had coverage of the 129 letters. Both neuron stages had coverage in both nuclear samples. The precursor nuclear libraries were small. Their total aligned bases were about one fifth of those in the cytoplasmic libraries. Zero coverage cannot establish absence. The nearby intron gave zero nuclear coverage through day 14. This test cannot establish when the 129 letters first entered new RNA. The next test needs direct measurements of newly made RNA at both starts.

## Data and reproduction

Each value is an arithmetic mean across two libraries, except day 14 cytoplasmic coverage. The recount3 file for SRR5680898 failed to open after three attempts. Its gene value was available. We did not substitute a zero. The two libraries do not establish independent donor replication.

The [NCBI table](https://ftp.ncbi.nlm.nih.gov/geo/rnaseq_counts/GSE100nnn/GSE100007_norm_counts_TPM_GRCh38.p13_NCBI.tsv.gz) gives transcripts per million (TPM) for gene 101928092. Its SHA-256 is d524deb85972dc66f897d92d97cfdfd6c068fb528b1d191f13292ba7b953d14f. We selected 16 nuclear and cytoplasmic runs using [ENA labels](../../human71/SRP109126.tsv). See the [means](summary.csv) and [run coverage](region.csv).

We summed recount3 base coverage over X and Y. We divided each sum by the region length and total aligned bases in billions. These unstranded values cannot distinguish full RNA versions. See [GRCh38 intervals](region.py) and the [download helper](../neural/parallel.py). We used Python 3.13 and pyBigWig 0.3.30 with remote access. Run here after the [TPM download](../../docs/REPRODUCE.md). The second command alone uses the saved coverage.

```sh
python3 region.py
python3 summarize.py ../context/tpm.gz
```

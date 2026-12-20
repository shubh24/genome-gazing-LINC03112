# Do levels of regulator RNA change as human neurons develop?

**Lower RNF2 RNA cannot explain all the observations. KDM2B merits a closer check.** These studies measure RNA. They cannot establish whether a protein controls the start of LINC03112.

## Matched donors

In [GSE67528](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE67528) we used the same 12 matched donors as the [RNA coverage comparison](../neural/report.md). KDM2B decreased in all 12 from stem cells to neurons. LINC03112 increased in all 12. RNF2 increased in eight donors over this interval. Both RNF2 and RING1 rose in every donor from stem cells to precursors.

| Gene | Stem cells | Precursors | Neurons | Donors with a decrease from precursors to neurons |
|---|---:|---:|---:|---:|
| RNF2 | 26.09 | 35.86 | 28.53 | 11 of 12 |
| RING1 | 36.98 | 159.83 | 129.91 | 10 of 12 |
| KDM2B | 49.56 | 35.80 | 31.16 | 11 of 12 |
| LINC03112 | 2.43 | 4.29 | 7.99 | 2 of 12 |

Values are [median gene measurements](donors.csv) in transcripts per million (TPM). We averaged libraries within each donor and stage. We compared the size of each donor's change from stem cell to neuron with the change in local RNA coverage. We used Spearman rank correlations of the fold changes. The [results](rank.csv) for coverage over the 129 letters were −0.52 for KDM2B and 0.02 for RNF2. For the ratio of this coverage to the shared region the results were −0.37 and −0.08. EZH2 gave −0.75 for this ratio. We examined several genes and endpoints in a small sample. A correlation can arise from a shared change in cell state. The coverage ratio cannot give the proportion of complete RNA versions.

## Separate human model

In [GSE100007](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE100007), KDM2B RNA fell at each stage in both replicate series in each [cell fraction](fractions.csv). Mean cytoplasmic TPM went from 29.82 in stem cells to 13.91 in precursors, 10.63 at day 14 and 4.86 at day 50. Mean nuclear TPM went from 14.46 to 10.36 to 5.64 to 5.22. Nuclear RNF2 RNA increased in both replicates at the first transition. Cytoplasmic RNF2 fell in one replicate and rose slightly in the other.

In the [one-donor long-read atlas](../brake/atlas.csv), KDM2B increased at the first transition in all three stocks. Its pooled value at day 30 was close to baseline. Thus a large fall in KDM2B RNA is not a consistent feature of all models.

A targeted search for human neural RNF2, RING1B or KDM2B perturbations did not identify a matched human neural series with a direct LINC03112 result. [GSE222464](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE222464) provides a potential follow-up in mouse neural precursors. Mouse gene tables may miss the equivalent sequence. No mouse analysis is included here.

## Reproduce

Use Python 3.11 or later. Follow the [coverage guide](../../docs/REPRODUCE.md) through coverage.py and retrieve the context TPM file. The [gene IDs](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gene&id=6045,6015,101928092,84678,54880,2146&retmode=json) refer to NCBI Gene. Use a temporary folder for sample labels. The following commands run from this directory.

```sh
d=$(mktemp -d)
curl -fsSL 'https://ftp.ncbi.nlm.nih.gov/geo/rnaseq_counts/GSE67nnn/GSE67528_norm_counts_TPM_GRCh38.p13_NCBI.tsv.gz' -o "$d/tpm.gz"
curl -fsSL 'https://www.ebi.ac.uk/ena/portal/api/filereport?accession=SRP056822&result=read_run&fields=run_accession,sample_alias,sample_title&format=tsv' -o "$d/aliases.tsv"
python3 compare.py ../context/tpm.gz "$d/tpm.gz" "$d/aliases.tsv" ../neural/coverage_runs.csv
```

The GSE67528 TPM file SHA-256 was 408d2e5220afcf1cf987a841413c4bf0249f40e61495b705fdeff617790cd8ac. The GSE100007 TPM file SHA-256 was d524deb85972dc66f897d92d97cfdfd6c068fb528b1d191f13292ba7b953d14f.

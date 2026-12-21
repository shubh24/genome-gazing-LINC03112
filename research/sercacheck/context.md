# Which cells have RNA for these proteins?

We wanted to know whether HeLa cells are a useful place to look for a small protein from TUNAR or LINC03112. We checked RNA in independent HeLa cultures. We also compared RNA levels during neural development. The RNA studies used different samples from the protein studies.

## HeLa cells

The two [control samples](hela.csv) in [GSE175677](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE175677) had ATP2A2 RNA levels of 157.4 and 151.4 transcripts per million (TPM). ATP2A2 encodes SERCA2. TUNAR measured zero in both. Whole-gene LINC03112 measured 0.028 and zero. The 129 bases had no signal in either control.

The other ten samples gave zero signal over the 129 bases and zero TUNAR TPM. Two of these samples had a RING1 knockout with partial RNF2 suppression. Whole-gene LINC03112 measured 0.023 and 0.053 TPM in these two samples. A comparison at this low level cannot test the effect of the two proteins reliably. The other eight samples had different treatments. They are not extra controls.

The [pump experiment](https://proteomecentral.proteomexchange.org/ui?pxid=PXD002815) used other HeLa cultures. We do not know whether those specific cultures made either small protein. These data make HeLa a poor choice for a positive control. Zero means no measurable signal in the specified data. It cannot establish biological absence.

## Neural cultures

![Whole-gene RNA levels in three stages](context.svg)

We reused the RNA tables from the [regulator analysis](../neuralreg/README.md). This comparison uses whole-gene RNA levels. It cannot distinguish complete RNA versions.

| Gene | Stem cells | Precursors | Neurons | Donors with an increase from stem cells to neurons |
|---|---:|---:|---:|---:|
| LINC03112 | 2.43 | 4.29 | 7.99 | 12 of 12 |
| TUNAR | 39.97 | 15.03 | 17.92 | 0 of 12 |
| ATP2A2 | 160.33 | 120.35 | 131.98 | 2 of 12 |

The table gives median TPM in [12 donors](donors.csv) from [GSE67528](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE67528). We averaged samples within each donor and stage. TUNAR fell in all 12 from stem cells to precursors. From precursors to neurons it rose in eight. The comparison depends on the starting stage.

An [independent series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE100007) separates the nucleus from the rest of the cell. In the [cytoplasm](fractions.csv), mean LINC03112 rose from 0.96 TPM in stem cells to 4.30 in day 50 neurons. TUNAR fell from 24.27 to 5.56. ATP2A2 fell from 63.14 to 27.85. Each stage has two libraries per cell fraction.

Both studies show that LINC03112 and TUNAR have different RNA patterns during development. These are mixed samples. The results cannot show that individual cells make both products. They do not establish that one peptide replaces the other or that either change affects calcium transport.

## Repeat the analysis

Run from this directory with Python 3.11 or later, curl and pyBigWig with remote support. For the HeLa study we used the NCBI TPM table on GRCh38 and the authors' hg19 signal tracks. We used the coordinates from the [mapping check](../ringpair/tracks.py). We report the mean signal over each interval, including zero for uncovered positions. X and Y are separate because this region occurs on both chromosomes. In the output, columns ending in positions count bases with positive coverage. The labels first and shared refer to the first and common last exon.

```sh
d=$(mktemp -d)
python3 hela.py "$d"
```

The SHA-256 for the GSE175677 NCBI TPM archive was `7b3c3ca9802a5de4feb3af8d034d4fb7a42331848d9f9532d5360971346a1c98`. Only the selected ranges of each signal file were read. The [neural regulator instructions](../neuralreg/README.md#reproduce) specify the sample files, commands and checksums for both neural studies. Use the same four inputs in the same order with this script.

```sh
python3 context.py ../context/tpm.gz "$d/tpm.gz" "$d/aliases.tsv" ../neural/coverage_runs.csv
```

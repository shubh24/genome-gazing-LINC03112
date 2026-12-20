# Could a protein normally limit RNA production at this site?

**RNF2 is a candidate. The experiment cannot establish a direct effect on LINC03112 during neuron development.** The idea is that removal of a protein that restricts RNA production could allow the longer RNA to accumulate.

## What changed in the experiment?

In [GSE104690](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE104690), the researchers used human embryonic stem cells with inactive RING1 and RNF2 genes. A separate copy supplied RNF2 while doxycycline was present. The researchers removed doxycycline. Many genes changed. This was a study of [how stem cells keep genes inactive](https://pmc.ncbi.nlm.nih.gov/articles/PMC5797497/). The LINC03112 calculations below are our secondary analysis.

![RNF2 RNA and the 129-letter region over seven days](timecourse.svg)

[RNF2 RNA](tpm.csv) fell from 15.86 to 4.92 transcripts per million on day 1. Whole-gene LINC03112 changed from 3.93 to 4.23. [Coverage over the 129 bases](runs.csv) went from 0.41 to 1.39. The two measures use different units. Neither measures the protein.

On day 5 the local signal was 10.63 times its day 0 value. The shared exon signal was 1.8 times its initial value. On day 6 the local signal fell to 2.42. The ratio to the shared region reached its maximum on day 3. The [second calculation](../rnfcheck/README.md) confirms that the increase extended across the exon. These measurements cannot establish the percentage of complete RNA versions.

We selected this time course after screening RNA joins for several proteins. We have one library per day, few reads at baseline and no matched series that kept doxycycline. All three limits matter. The change could result from another protein, a change in cell state or altered RNA lifetime.

## Checks against other explanations

- Two libraries with partial suppression of RING1 and RNF2 had less RNF2 RNA than the Control2 pair. They showed no clear increase over the 129 letters. The BCOR withdrawal series also lacked a sustained increase.
- In [HAP1 cells](https://www.ebi.ac.uk/ena/browser/view/SRP132194), removal of RING1B, another name for RNF2, gave local signals of 0.88 and 1.11. Controls gave 1.18 and 0.20. Shared coverage rose more on average. This is a different cell type.
- Two KDM2B knockout clones had whole-gene LINC03112 values of 5.43 and 6.72 versus 1.48 in the single control. Both had more signal over the 129 bases. Both had a lower ratio to the shared exon. This fits a broader RNA change. It weakens the specific version hypothesis for KDM2B.
- In [H9 cells](https://www.ebi.ac.uk/ena/browser/view/SRP068192), the ranges for EZH2 loss, control and replacement overlapped for local coverage. In [H1 cells](https://www.ebi.ac.uk/ena/browser/view/SRP095403), two EZH2 knockout samples had local signal and both controls had zero. Only one marker join appeared in the two knockout samples combined. These results need more data.
- In the [original atlas](atlas.csv) RNF2 RNA fell from day 0 to day 30 in two of three stocks. KDM2B rose early in all three. The [12-donor test](../neuralreg/README.md) shows why neither protein explains all the data.
- [Four mouse tables](mouse.csv) from [GSE222464](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE222464) include Rnf2 and Kdm2b. None lists Linc03112 by name. This check cannot exclude an equivalent sequence under another name. We later [tested the raw reads](../gse222464/README.md) at the [mouse locus](../mouse/report.md).

## Binding evidence

We compared the authors' [protein binding tracks](binding.csv) around the two starts. In the wild type RNF2 track the mean signal in a 1,001-base window around the start with the sequence was 1.56. At the other start it was 1.09. The surrounding 20,001-base region averaged 0.60. Input DNA values were 0.46, 0.55 and 0.52. The KDM2B track had substantial signal at both starts. These are descriptive within-track measurements. Track scales differ. There is no statistical peak test here. A separate [ENCODE peak](../regulators/README.md) was 288 bases from the start with the sequence. Nearby binding cannot establish direct regulation.

## Reproduce

Use Python 3.11 or later, remote-enabled pyBigWig, curl and DuckDB. Follow the [methods](../../docs/REPRODUCE.md) to create the human screen and the two atlas parquet files. Run here.

```sh
python3 fetch.py
python3 quantify.py
python3 binding.py
curl -fsSL https://ftp.ncbi.nlm.nih.gov/geo/rnaseq_counts/GSE104nnn/GSE104690_norm_counts_TPM_GRCh38.p13_NCBI.tsv.gz -o tpm.gz
python3 timecourse.py tpm.gz
python3 draw.py
python3 atlas.py
python3 mouse.py
```

The 53 libraries include selected groups from four studies. The program uses the earlier coverage method on X and Y. It divides the sum of base depths by interval length and the library's aligned bases in billions. The shared interval has 1,264 bases. The other check uses 1,263. Missing join entries stay blank. Binding tracks use X only. Read counts and RNA labels come from ENA. Gene TPM comes from NCBI. Atlas values use pooled assignments per million retained counts within each group. They do not measure absolute RNA copies per cell.

# Which human neural cultures have RNA over the 129 letters?

**The signal occurs in several neuron types and in forebrain precursors.** These are measurements of cell cultures. They cannot show what each individual cell makes.

## Cell types

[SRP074715](https://www.ebi.ac.uk/ena/browser/view/SRP074715) included three relevant samples. The eight runs for each type share one BioSample accession. This comparison has only one registered sample per type. The runs cannot establish a population difference.

| Culture | BioSample | Runs with signal over 129 letters | Median signal | Median shared region |
|---|---|---:|---:|---:|
| Cortical neurons | SAMN04964694 | 8 of 8 | 0.980 | 4.053 |
| Dopaminergic neurons | SAMN04964693 | 6 of 8 | 0.183 | 1.825 |
| Astrocytes | SAMN04964664 | 0 of 8 | 0 | 0.378 |

Astrocytes also had little signal in the shared region. Low total expression could explain the missing signal. We cannot conclude that astrocytes never include the sequence. See the [sample and run list](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=SRP074715&result=read_run&fields=run_accession,sample_title,sample_accession,experiment_accession&format=tsv).

## Developing medium spiny neurons

In [SRP150394](https://www.ebi.ac.uk/ena/browser/view/SRP150394), all 12 runs showed signal. In control cultures, the median rose from 0.477 at day 20 to 1.896 at day 40. Shared signal rose from 3.891 to 10.721. Each group had three runs. In cultures without CTIP2 the median over the 129 letters rose from 1.004 to 1.638. The [study](https://pmc.ncbi.nlm.nih.gov/articles/PMC6739739/) tested CTIP2. It did not remove LINC03112. The comparison does not establish direct regulation.

## Newly made RNA in forebrain precursors

[SRP063998](https://www.ebi.ac.uk/ena/browser/view/SRP063998) includes day 26 forebrain precursors. The study used 4sU to label new RNA after DRB treatment. Both technical replicates at 60 minutes had signal over the 129 letters. Only the second had marker join reads (six). At 120 minutes one of two replicates had signal over the region and five marker reads. See the [sample record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1890849). Label times are minutes within one developmental stage. These observations cannot measure a change in production or lifetime between stages.

## Method and limits

We selected studies after a search of the indexed RNA screen for neural cell labels. We then used ENA to include runs missing from the screen. See [run results](runs.csv) and [group medians](summary.csv). A blank join count indicates no record in the filtered screen. A zero coverage value indicates no overlapping signal. Coverage sums the X and Y signals over GRCh38 positions 2,584,026–2,584,154 and 2,566,029–2,567,292. Coordinates include both ends. We divide by interval length and by total aligned bases in billions. Detection means positive coverage over any part of the region. The data cannot distinguish strands, complete RNA versions or translation. Compare values within each project only.

Use Python 3.11 or later, curl and pyBigWig with remote support. Prepare screen.tsv with the [human coverage instructions](../../docs/REPRODUCE.md). Run the commands in this directory. The collector uses the existing neural download helper.

```sh
python3 collect.py
python3 summarize.py ../neural/screen.tsv
```

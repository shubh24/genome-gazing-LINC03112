# Which LINC03112 RNA version occurs in human neurons?

The [neuron atlas](https://pmc.ncbi.nlm.nih.gov/articles/PMC13534637/) provides an independent test of the earlier short reads. The [processed data](https://zenodo.org/records/16897791) contain two retained LINC03112 transcript models. We verified their labels, exon boundaries and reference sequences. In model PB.107472.768 the complete predicted A and B sequences start at positions 458 and 352, respectively. Model PB.107472.770 lacks both. The two models use different first exons. They share most of the last exon.

| Stage | Reads assigned to the model with A and B | Reads assigned to the other model | Share with A and B | Both models per million retained counts |
|---|---:|---:|---:|---:|
| Day 0 stem cells | 9 | 268 | 3.25% | 2.65 |
| Day 4 intermediate cells | 28 | 231 | 10.81% | 1.58 |
| Day 30 cortical neurons | 403 | 105 | 79.33% | 3.25 |

The share for each stage is the sum of counts for the first model divided by the sum for both models. The per-million comparison uses the sum across all rows of the filtered expression table. It cannot measure synthesis or absolute copies per cell. Between days 0 and 30 the model with both recipes increases from 0.086 to 2.577 per million. The other decreases from 2.562 to 0.671. The total for both increases by about 23%. The main change in this study is which RNA version is present.

## Check by cell stock

| Stock | Day 0 | Day 4 | Day 30 |
|---|---:|---:|---:|
| 1 | 1.7% | 26.2% | 75.4% |
| 2 | 0% | 12.2% | 81.9% |
| 3 | 5.4% | 3.9% | 77.2% |

Each stock has one day 0 sample and two samples at each later stage. All six day 30 samples have a higher share than any day 0 or day 4 sample. The timing of the early increase differs. The three stocks came from one male donor in an induced neuron model. These counts cannot establish a population effect.

## Limits

The atlas groups reads into transcript models. Starts can vary within a model. A read assigned to a model need not cover every letter of that model. Rare versions can fail the study filters. The X and Y copies can be difficult to distinguish. A short annotated version of ENST00000841000.1 uses the same join but ends before the recipe. A join alone cannot establish recipe inclusion in other tissues.

The atlas protein search database has 165,003 entries. Neither full predicted sequence occurs in it. This analysis does not test the original mass spectra. The RNA version with both recipes does not identify the reading frame that ribosomes use.

## Files and checks

The files samples.csv and groups.csv contain the counts. The files models.csv, locus.gtf and sequence_matches.csv contain model details. The sequence offsets in the CSV start at zero. A value of -1 indicates no match. The files counts.py and verify.py calculate the tables from the atlas. Run them in this folder with Python and DuckDB for counts.py. The sequence check uses the local reference in ../../rna-pairs/fields.py.

The file parts.py reads selected ZIP entries from Zenodo V47.zip using the last 131072 bytes saved in index.tail. It checks the CRC of each selected entry. To restore the large inputs, run `python3 parts.py final_transcripts.fasta final_transcripts.gtf hybrid.fasta`. The complete ZIP was not required.

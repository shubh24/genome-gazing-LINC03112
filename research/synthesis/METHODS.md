# Reproduce the RNA comparisons

Use Python 3.13 and curl. The new scripts use the Python standard library. The earlier coverage calculation also needs pyBigWig with remote access. Keep source data outside Git. All programs below start in `research/synthesis`. Run the commands in one shell.

## Check saved results

```sh
python3 check.py
python3 starts.py
```

[starts.py](starts.py) uses the GRCh38 sequence in the repository, [atlas exons](../longreads/locus.gtf) and [organoid boundaries](../replication/organoid.csv). It reads the reverse strand in the direction of transcription. The Y model lies within a region identical on X. The code checks the full A sequence in each model. It searches from the beginning of each first section through the A start for ATG, the DNA spelling of the standard RNA start AUG. It finds the first stop in the same group of three. Positions in [starts.csv](starts.csv) include both ends. Each stop position gives the first base of the stop. Peptide lengths exclude the stop. The search does not test other possible start signals, translation efficiency or structural constraints.

## Check the FANTOM5 result

```sh
work=$(mktemp -d)
python3 fetch_cage.py "$work"
python3 cage.py "$work"
```

- Source data are the [UCSC FANTOM5 tracks](https://genome.ucsc.edu/cgi-bin/hgTrackUi?db=hg38&g=fantom5), version FANTOM5 reprocessed7 on hg38. [fetch_cage.py](fetch_cage.py) records the API calls. We selected all reverse strand samples with “differentiation to neuron” in the long label. We used the category in the track metadata and the day and repeat in the long label. Some short labels disagree with long labels. L1 and L2 correspond to control categories 1 and 2. L3 and L4 correspond to the other two categories in numerical order. They represent four series. We did not compare clinical groups.
- We obtained both tag counts and tags per million at individual positions. The search used X and Y from 2,583,000 to 2,609,900 in zero-based coordinates with the last position excluded. We identified the published robust peaks in two intervals around the first sections. We excluded two positive strand peaks at CD99P1. We applied the three reverse strand X windows at the matching Y positions. Y had no robust peaks in the two intervals. No Y track was available in L2. For that series we used X alone. The other three had no X signal in the requested interval. We recorded empty intervals separately from absent chromosomes. Empty tracks cannot establish a biological absence.
- [cage.py](cage.py) multiplies each track value by the number of covered bases inside the window. It adds the values over each peak. It checks all 30 reported X peak values against the UCSC peak table within 0.00501 tags per million. It also checks the samples absent from that table against their individual X tracks. Counts and normalized values must agree on the presence of a signal. [cage_inputs.csv](cage_inputs.csv) records the SHA-256 digest of each coordinate array in compact JSON with sorted keys. This excludes request times. A missing chromosome has an empty array and a separate status.
- [peaks.csv](peaks.csv) gives one-based inclusive coordinates. The interval called `between` runs from 2,584,154 through 2,584,259. At those starts the complete A start is present and the complete B start is absent. The site called `short_site` is 2,584,187. These two windows overlap. Do not add them. [atlas_totals.csv](atlas_totals.csv) comes from TotalCounts_Rev across the whole atlas, including other cell types. The narrower time course is in [cage.csv](cage.csv).
- We compared day 6 with day 12 after inspection. For each repeat label we calculated (long on day 12 / other on day 12) divided by (long on day 6 / other on day 6). Library normalization cancels within each sample. [widths.csv](widths.csv) leaves the ratio blank if any count is zero. We widened both peaks by the same number of bases on each side. Wide windows can include unrelated starts. The three repeat labels do not represent independent donors. There is no prespecified statistical test or claim of significance.

## Check the paired RNA results

First follow [Human coverage and side analyses](../../docs/REPRODUCE.md#human-coverage-and-side-analyses) through `python3 coverage.py`. To reuse a local cache, replace `../neural` with the directory that contains `coverage_runs.csv` and `coverage/`.

```sh
python3 paired.py ../neural
```

[paired.py](paired.py) reuses the earlier grouping and sample exclusions. We selected the two projects with a matched precursor and neuron comparison. We also checked one matched three-dimensional culture series. We used 63 runs from SRP056822, 75 from SRP124299 and 48 from SRP047194. Public labels in the second project give 18 corrected groups. We did not assume 19 independent people. The third includes related families. The first two contain patient and control lines. See [the original sample checks](../neural/report.md).

We sum coverage on X and Y at each base. The data lack strand information. We check four regions against the original table for each run. The code gives zero-based, half-open coordinates. The shared region has 1,264 bases. We checked a 600-base subset. The next 169 bases after A lie in the same first section. The 106 bases before A start at B in the direction of reading. The 73 bases called `B_start_side` would be absent in the shortest model. Coverage cannot connect these bases to the same molecule.

We combine runs within each group and stage before division. For each group we divide coverage by all covered bases in the library, or by coverage in the comparison region. We divide the later ratio by the earlier ratio. Region lengths cancel. We omit a group if either denominator or the initial numerator is zero. A final zero is valid. We add no counts. [changes.csv](changes.csv) gives the median and the range of medians after omission of one eligible group at a time. This range is a sensitivity check. It is not a confidence interval.

## Audit the public summaries

```sh
curl -fsSL https://ftp.ncbi.nlm.nih.gov/geo/series/GSE244nnn/GSE244655/suppl/GSE244655_LR_transcriptome.gtf.gz -o "$work/frac.gtf.gz"
curl -fsSL https://ftp.ncbi.nlm.nih.gov/geo/series/GSE180nnn/GSE180240/suppl/GSE180240_RAW.tar -o "$work/initiation.tar"
python3 availability.py "$work"
python3 check.py
git diff -- '*.csv'
```

[availability.py](availability.py) verifies both file hashes. It checks all 19,972 transcript entries and all listed exons on X and Y for overlap with 2,584,026 to 2,584,154. It checks all 24 count tables in the second archive. Each has 79,885 feature rows and five summary rows. Each row has a label and a count. Neither table set can identify which translation start is active. We did not process new raw ribosome reads in this analysis.

## Check which public tables reuse earlier data

Can the summary tables locate the start of reading? We would need positions for the ribosome fragments. The file audit above found counts for whole features only. A label and a count do not give the location of each fragment.

We also checked whether the 24 tables belong to a study already used here. A shared public sample accession would identify overlap. We used the [earlier ENA metadata fields](../history/early.md) and the archived GSE180240 table names. No genome alignment is necessary for this test. Use the same shell and temporary directory as above.

```sh
curl -fsSL 'https://www.ebi.ac.uk/ena/portal/api/filereport?accession=SRP328685&result=read_run&fields=run_accession,study_accession,sample_accession,experiment_title,sample_title,sample_alias,library_strategy,scientific_name&format=tsv' -o "$work/SRP328685.tsv"
python3 overlap.py "$work/SRP328685.tsv"
python3 check.py
```

[overlap.py](overlap.py) compares the public sample accessions and assay labels in [tables.csv](tables.csv) with the [ENA study](https://www.ebi.ac.uk/ena/browser/view/SRP328685). It requires unique run accessions and one match per table. All 24 matched. We excluded none. The SHA-256 digest of the sorted run, project, sample alias and title fields was `e9f8c4519546df5ebabc9d2b64cc1435cdad272df3b798509ff00406528c4f3c`. The script uses tab separators and one newline per row.

The [eight groups](overlap.csv) each contain three runs. The [earlier run index](../../human71/report.md) used this study. The [early pause screen](../../rawcheck/runs.csv) sampled parts of two human files. Both came from the zero-hour ribosome group. Neither came from the six-hour treatment or its solvent control. The labels in the table preserve the archive spelling. They describe treatments and sampling times. They do not represent developmental stages or independent donors. We inspected no new raw reads. This check cannot establish or exclude translation of A or B.

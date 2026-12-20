# Did both copies of the 129 letters disappear?

**Two public deletion records each report one sample with both copies deleted. Neither record gives independent confirmation of the two-copy loss or a health outcome.** The intervals overlap. The same sample could account for both calls. These are leads for validation.

## The two signals

We checked the [gnomAD structural variant release](https://gnomad.broadinstitute.org/news/2023-11-v4-structural-variants/) using the version 4.1 files. A call is a prediction from sequencing data. The file defines N_HOMALT as the count of samples with the alternate version on both copies. We used the [reported positions and counts](overlap.csv) for GRCh38. The VCF position is the base before a symbolic deletion.

| gnomAD ID | Deleted bases on X, inclusive | Length | Samples with a call | One copy deleted | Both copies deleted |
|---|---|---:|---:|---:|---:|
| [DEL_CHRX_35C819A3](https://gnomad.broadinstitute.org/variant/DEL_CHRX_35C819A3?dataset=gnomad_sv_r4) | 2,583,001–2,590,000 | 7,000 | 62,688 | 19 | 1 |
| [DEL_CHRX_9329ACB2](https://gnomad.broadinstitute.org/variant/DEL_CHRX_9329ACB2?dataset=gnomad_sv_r4) | 2,515,443–2,641,583 | 126,141 | 63,028 | 33 | 1 |

The small deletion includes the entire first exon of [PB.107472.768](../longreads/locus.gtf). It includes the proposed start of the RNA, both peptide sequences and the join boundary. It leaves the other model's first exon and the shared last exon outside the deletion. The larger interval covers both models. Neither deletion isolates a peptide effect.

## Reasons for caution

- The 129 letters lie in [PAR1](https://pmc.ncbi.nlm.nih.gov/articles/PMC9194956/), the part of the X and Y chromosomes with a shared sequence. Reads can [map to the wrong chromosome](https://pmc.ncbi.nlm.nih.gov/articles/PMC7374973/). Typical XX and XY cells each have two copies here.
- The 7,000-base call uses read depth alone. The larger event also has paired and split reads at the site. These evidence labels apply to the whole record. We cannot determine which evidence supports the sample with two copies missing.
- For the smaller deletion, all 21 reported deleted copies came from XY samples. For the larger deletion, 34 of 35 did. About half the samples with calls at either site were XY. This imbalance warrants a check of the measurement. It cannot establish an error.
- Among [other regional records and the two candidates](regional.csv), 463 PASS deletions wholly in PAR1 had 20–40 alternate copies. In 27 of these, at least 95% of the alternate copies were in XY samples. This occurred for 8 of 20 records with depth evidence alone. We chose these limits after we saw the candidates. These records can overlap. This comparison cannot estimate a false positive rate.
- The [gnomAD team](https://discuss.gnomad.broadinstitute.org/t/skewed-sex-distribution-of-svs-in-par1/804) described problems with depth measurements at two **different** PAR1 deletions, A32E6267 and B990CE03. Neither includes our 129 letters. Their review did not validate our two candidates.

## What does non_neuro mean?

The [gnomAD genome definitions](https://gnomad.broadinstitute.org/news/2020-10-gnomad-v3-1-new-content-methods-annotations-and-data-availability) include samples from outside neurological and psychiatric case-control studies. They also include comparison participants from those studies. A person recruited for a different reason could have a neurological condition. A comparison participant need not have received a complete neurological examination.

The [v4 structural variant release](https://gnomad.broadinstitute.org/news/2023-11-v4-structural-variants/) points to the v3 genome cohort. The [gnomAD team](https://discuss.gnomad.broadinstitute.org/t/how-were-participants-recruited-into-v3-1-2/166) confirms the same recruitment for v3.1.2 and v4 genomes. The [v4.1 file explanation](https://discuss.gnomad.broadinstitute.org/t/v4-1-structural-variants-bed-files/402) confirms separate frequency annotations in one file. The v4.1 header gives counts for each group. It does not repeat the recruitment rules. We use the published genome definition.

## What happened to the people?

The [subset file](groups.csv) reports one homozygous call per site in non_neuro and zero in controls_and_biobanks. These counts reuse the same underlying studies. The labels give no developmental history, diagnosis or normal examination. A missing control label does not imply disease. The [Europe PMC searches](literature.csv) found no result by either ID, the full file IDs or the two pairs of coordinates with locus terms. A positive control returned results. Other names, reference versions and supplementary tables can evade this search.

## Separate clinical records

We retrieved the [original ClinVar submissions](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=clinvar&id=150040,146330,59167,148818,147731,146003,155630&rettype=vcv&is_variationid=true&retmode=xml) for seven of the [71 earlier loss records](../disruption/losses.csv) whose names end in x0. All seven contain an AbsoluteCopyNumber field of zero. All seven intervals extend beyond the shared X and Y region into X-specific DNA. The public records do not independently establish loss of the second PAR1 copy at the target. We cannot link these records to either gnomAD call.

The [smallest clinical interval](https://www.ncbi.nlm.nih.gov/clinvar/variation/150040/) covers 1,982,244 bases and 26 genes. Its submission reports low muscle tone and facial differences. Other records include short stature or a broad category that combines developmental and physical findings. The [seven intervals](clinical.csv) cover 26–128 listed genes each. We cannot attribute any reported feature to LINC03112. We did not use or store participant identifiers.

## Next decisive evidence

An authorized review by the source study could determine whether both calls come from the same sample. Check reads at both deletion boundaries and coverage against flanking DNA. Verify loss on both chromosome copies with independent data that resolve the shared region. Check whether a separate intact copy remains elsewhere. Only after confirmation would an aggregate comparison of developmental outcomes and controls test the association. A confirmed deletion would still affect more than the peptide.

## Reproduce

Run `python3 scan.py` and `python3 literature.py` here with Python 3.11 or later and curl. The [source manifest](sources.csv) gives the inclusive byte ranges, URLs and SHA-256 values. These ranges apply to release 4.1. The VCF identifiers contain the original v3 prefix. The first X and Y blocks start at the first indexed chromosome records. The Y records start after our target. We counted the PAR1 locus once. The scan checks sorted positions through 3 Mb and compares the two candidate rows with the subset file. It retains PASS intervals with POS through END overlapping the target. A complex interval can overlap without deleting the target. We restricted the two-copy test to records with type DEL. The clinical and literature APIs can change.

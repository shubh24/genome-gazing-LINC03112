# Natural changes to the human sequence

**Two human variants predict an early stop in A. We found no health records linked to them in the databases we checked.** We cannot tell whether the people had symptoms or typical development.

## Human observations

We read the [gnomAD v4.1](https://gnomad.broadinstitute.org/news/2024-04-gnomad-v4-1/) chromosome X genome data directly. All five rows below passed the genome filters. Each had zero reported homozygotes. The counts are copies of the alternate allele divided by all called copies at that site. They do not give a count of people with complete loss. This region is shared between X and Y. We did not count Y again.

| GRCh38 X position and change | Identifier | Copies | Predicted effect on A | Predicted effect on B |
|---|---|---:|---|---|
| 2584065 C to T | [rs1313712262](https://gnomad.broadinstitute.org/variant/X-2584065-C-T?dataset=gnomad_r4) | 8 / 151,886 | Stop at 30 after 29 amino acids | Valine to isoleucine at 66 |
| 2584077 G to T | [rs2046169077](https://gnomad.broadinstitute.org/variant/X-2584077-G-T?dataset=gnomad_r4) | 1 / 151,822 | Stop at 26 after 25 amino acids | Arginine to serine at 62 |
| 2584153 A to G | [rs2046169514](https://gnomad.broadinstitute.org/variant/X-2584153-A-G?dataset=gnomad_r4) | 1 / 149,052 | Start ATG becomes ACG | Histidine at 36 stays the same |
| 2584027 C to G | [rs1388850902](https://gnomad.broadinstitute.org/variant/X-2584027-C-G?dataset=gnomad_r4) | 1 / 151,860 | Stop at 43 becomes serine | Outside B |
| 2584128 G to A | [rs2046169388](https://gnomad.broadinstitute.org/variant/X-2584128-G-A?dataset=gnomad_r4) | 4 / 151,262 | Threonine at 9 stays the same | Stop at 45 after 44 amino acids |

These are predictions for the proposed reading frames. Conventional annotations can miss them. The two early stops precede the proposed pause at 35. Both also change B. Neither can distinguish a pause from a finished product. The start change and the B stop provide complementary comparisons. ACG can sometimes permit initiation. The change does not prove loss of translation. In variants.csv the new amino acid at the start gives the internal codon meaning only. The normal stop change predicts 133 amino acids before the next in-frame stop if translation follows [model PB.107472.768](../longreads/locus.gtf) through the join. We have no peptide measurement from a carrier.

## What happened to the people?

The [Ensembl phenotype queries](phenotypes.csv) returned zero entries for each of the five identifiers. The UCSC clinvarMain track returned zero overlapping records. These searches can miss associations. The public frequency data do not link variants to development, age or clinical findings for each person. The absence of homozygotes tells us little for such rare variants. It gives no evidence that loss of both copies is lethal. A second copy could retain function. We also lack information about other changes on the same chromosome.

A useful next source would be a published cohort with confirmed variants and comparable developmental measurements in carriers and controls. Check whether the longer RNA is present, whether the second copy is intact and whether the same changes occur in relatives. Do not infer a diagnosis from these counts.

## Reproduce

Run `python3 analyze.py` in this directory with Python 3.11 or later and curl. The program retrieves about 6.5 MB and writes the tables. Run in a clean copy. The [source list](sources.csv) includes request URLs and hashes. Byte ranges are inclusive and come from the chromosome X tabix indices for gnomAD v4.1. A zero end means the full API response. API timestamps and results can change.

We checked X positions 2,584,026–2,584,154 inclusive. The script checks genome and exome records on both sides of the interval. The exome file had no variants there. No inference about coverage follows. We merged alleles by position and DNA change across gnomAD, UCSC dbSNP 155 and Ensembl. These sources overlap. The [44 alternate alleles](variants.csv) were all single-base changes. No small frameshift appeared. The script stops on other variant types. This test does not cover large deletions. Of 25 genome variants, 24 passed filters. Blank genome fields mean no matching record. The predicted effects use the reverse strand. An asterisk indicates a stop signal. The [reference](../../human.json) and [RNA model](../longreads/locus.gtf) define the calculation.

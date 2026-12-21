# Brain fraction search methods

20 December 2026 local time. Run from this directory with Python 3.11 or later, the standard library and curl. Keep the downloaded files outside the repository. The full commands regenerate the results in this directory. Run the last command alone to check the saved tables offline.

```sh
set -e
w=$(mktemp -d)
python3 fetch.py "$w"
python3 scan.py "$w"
python3 check.py
```

## Input records

1. [PXD027456](https://www.ebi.ac.uk/pride/archive/projects/PXD027456) contains post-mortem human angular gyrus samples from five controls and five people with Alzheimer’s disease. We combine groups for a detection check. The [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC9123841/) defines fractions 1 to 6 as pellets and 7 as cytosol. Each sample gave seven measurements. No individual identifiers enter the saved results.
2. The [project index](https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD027456/files?pageSize=100) lists 70 raw files and a 6,139,605,239-byte archive. We inspected the final 65,536 bytes to locate the ZIP directory. The [retrieval script](fetch.py) requests bytes 6,092,234,331 through 6,139,605,238 inclusive of txt.zip. This 47,370,908-byte suffix contains both required files and the central directory. Reading complete peptides.txt and proteinGroups.txt through Python ZipFile checks their CRC values. The recorded hash is for the suffix only. A connection failure on the first download required a retry.
3. The submitted mqpar_txt.txt specifies MaxQuant 1.6.5.0, reviewed human UniProt UP000005640, Trypsin/P digestion, up to two missed cuts, seven amino acids minimum, maximum mass 4,600 Da and matching between runs. We cannot reconstruct the exact historical list from the name. Our reference uses UniProt 2026_04, reviewed primary human sequences in UP000005640. It contains 20,414 entries. The live source can change. Compare [SHA-256 checksums](sources.csv) with the saved versions.
4. [PXD014376](https://www.ebi.ac.uk/pride/archive/projects/PXD014376) supplies the independent Higginbotham workbook. We checked its PRIDE SHA-1 and counted exact nonempty matches in the gene symbol column of 3,995 protein rows. This is a comparison of labels only. The column lacks a LINC03112 entry. No protein totals were combined across studies.

## Sequence tests

The [script](scan.py) takes the A prediction from the [earlier comparison](../kozak/example.csv). Its three predicted pieces after complete digestion are the first ten, middle 24 and final eight amino acids. reference_AL0 to reference_AL3 count primary reference sequences containing the full prediction or each of the three pieces in that order. Isoleucine and leucine count as identical because they have the same mass.

Of 4,367 protein groups we kept 4,262 after excluding reversed sequences, contaminants and entries identified only by a modification site. We screened their headers for LINC03112. Separately, of 42,484 peptide rows, 42,108 survived the reversed sequence and contaminant filters. We tested every complete reported peptide for a continuous match anywhere within A. We used both exact letters and equivalent isoleucine and leucine. The minimum length was seven. All retained rows had a direct assignment in at least one run. These are reported peptide rows, not spectra or intact protein counts.

## Controls

We used the 149 entries with a transmembrane annotation among 770 reviewed primary human sequences up to 100 amino acids. Some annotations are predictions. The respiratory subgroup uses gene names beginning ATP5M, UQCR, COX6, COX7 or COX8. We added two soluble comparison proteins. We cross-checked study accession assignments against actual peptide sequences. One membrane control had assigned peptides but no unique sequence under the current mapping. The mapping uses the primary reference only. It does not exclude every alternative isoform or unannotated product.

In [controls.csv](controls.csv), in_group records membership in a retained protein group. direct_peptides counts directly observed study peptide assignments consistent with the reference. unique_direct counts the subset with only one matching reference entry. Each fraction column counts brains with a direct assignment of any unique peptide in that fraction. We count only the MaxQuant label By MS/MS. pellet_brains takes the union across fractions 1 to 6. No strength or abundance cutoff was added. second_symbol indicates an exact gene symbol in the other workbook.

In the additional [overlap check](span.csv), the maximum is the largest number of amino acids in the intersection of a single unique peptide and one UniProt membrane interval. Positions are one-based and inclusive. Each peptide had only one position in its parent. A value of one in entire_span means a single unique peptide covered at least one complete annotated interval. This is a descriptive check after selection on peptide recovery.

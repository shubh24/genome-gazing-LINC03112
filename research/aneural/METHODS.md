# Methods for the developing brain protein search check

20 December 2026. Use Python 3.11 or later with the standard library and curl. Run in this folder. The [seven files](sources.csv) total about 126 MB. Store them outside Git. The final command alone checks the saved counts offline.

```sh
set -e
w=$(mktemp -d)
python3 fetch.py "$w"
python3 screen.py "$w"
python3 check.py
```

## Sources and scope

- [Duffy et al.](https://doi.org/10.1038/s41593-022-01164-9), Supplementary Table 2, is the source of published assignments. The [PMC text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10198132/) describes the protein searches. The PMC file links did not deliver the workbook here. We used the publisher's direct link from the paper. We skipped the legend and read worksheets 2–5 from the Excel XML. The last sheet is a reanalysis of Johnson et al. We did not verify the search database for that sheet.
- [PRIDE PXD035950](https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD035950/files?pageSize=200) provided the three reference FASTA files and matching MaxQuant settings. The six file sizes and SHA-1 hashes must match the PRIDE index. The [download script](fetch.py) verifies all seven source files by SHA-256. Some transfers required resumption. The screen reads complete files only. No raw mass spectra, clinical records or individual identifiers were used.
- The same publication supplied GSE180240 for [E058](../../experiments/E058.md) and related ribosome tests. These measurements use the proteomics data. The NGN2 system uses a protein that drives cells to develop into neurons. These counts do not represent donors, individual spectra or independent replications. E042 used PXD069736.

## Comparison rules

1. We use the [A prediction](../kozak/example.csv) and the three [standard trypsin fragments](../peptide/findings.txt) from E040. Trypsin is the enzyme that cuts the chains. The settings in all three [searches](searches.csv) specify Trypsin/P, minimum length seven and a maximum peptide mass of 4,600 daltons.
2. We search the whole sequence of each listed protein for the complete A chain or each complete expected fragment. This includes longer predictions. We repeat the full-chain check and search fragments with isoleucine and leucine treated as equal. The any7_IL column counts records containing at least seven consecutive residues in common. These words are only a partial-match check. [TUNAR](TUNAR.csv) uses the human sequence from E043.
3. Columns A and P supply the open reading frame identifier and its predicted protein. An open reading frame is a sequence that can specify a protein. Every assignment in the three new panels has an exact identifier and sequence match in the corresponding FASTA file. The columns B, D and E supply [chromosome and ends](loci.csv). Count overlap on either strand with GRCh38 chrX or chrY 2,584,026–2,584,154 inclusive. This interval check includes any intervening DNA. It supplements the sequence test.
4. We report counts per worksheet. We found 4,102 distinct identifiers across the three brain tissue sheets, versus 4,104 in the article. We could not resolve that difference. The union across all four sheets contains 4,536 identifiers. No headline count was used as a denominator. The results are protein assignments. A listed protein can have only part of its sequence measured.
5. The short-sequence comparison is exploratory. We select distinct sequences within ten residues of 42 using only the standard amino acid alphabet. Following [E004](../location/README.md), we take the maximum mean Kyte–Doolittle score over 19 consecutive residues. This score describes how strongly the sequence avoids water. Stored sums use weights multiplied by ten. Divide by 190 for the mean. A scores 634 / 190. The extra threshold of 2.0 corresponds to 380. We selected this looser threshold after seeing no match to the stricter one. No causal interpretation follows. Sequence controls are predictions and can differ in abundance or in whether they exist at all.
6. The [offline check](check.py) compares the saved tables, A fragments and artificial exact, equal-mass and negative test strings. Run the full commands to reproduce the source comparison.

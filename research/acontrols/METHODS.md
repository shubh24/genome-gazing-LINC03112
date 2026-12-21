# Reproduce the short protein comparison

## Sources and procedure

1. The original human study is [Carlyle and colleagues](https://doi.org/10.1038/s41593-017-0011-2), [PXD005445](https://www.ebi.ac.uk/pride/archive/projects/PXD005445). It pooled adult brain tissue separately for seven regions before separation and mass spectrometry. Our unit is a reference protein. We do not treat regions or scans as independent donors. The [input file](inputs.csv) records URLs, bytes and SHA-256 checksums. We used the original MaxQuant output because the PMC supplements did not provide the complete peptide spreadsheet.
2. Fetch the last 80,000 bytes of MaxQuant_Output.zip (6,219,995,124 bytes). Use the ZIP directory to locate txt/peptides.txt. Retrieve its compressed data in sections of at most four million bytes. Verify the length and CRC32 before using the table. The table checksum applies to the uncompressed member. We did not download or verify the whole archive.
3. Of 147,941 rows, 146,914 lacked reverse or contaminant flags. Keep lengths of at least seven amino acids with at least two tandem mass spectra in total. This leaves 115,797 rows. Require a direct identification by tandem mass spectrometry in at least one pool among AMY, CBC, DFC, HIP, MD, STR and V1C. This leaves 111,457. One row had no assigned protein and a reverse sequence as its leading entry. Excluding it gave the published 111,456. We did not estimate new identification error rates. The study reports a 1% false discovery rate threshold for peptides and proteins.
4. We retrieved 509 reviewed human entries of 30 to 90 amino acids from [UniProt](https://www.uniprot.org/proteomes/UP000005640) on 20 December 2026 local time. The reviewed FASTA response reported release 2026_04. Require evidence at the protein level. Of 354 passing entries, 290 matched a complete protein sequence at one gene in [GENCODE v21](https://www.gencodegenes.org/human/release_21.html), the study release. Use the canonical sequence of each entry. Count UniProt TRANSMEM annotations. The narrower soluble subset requires mention of cytoplasm, cytosol or nucleus without a membrane annotation. These annotations can include predictions.
5. Match stable gene IDs to the [Human Protein Atlas v25.1 consensus tissue table](https://v25.proteinatlas.org/humanproteome/tissue/data). For the primary comparison require values in amygdala, basal ganglia, cerebellum, cerebral cortex and hippocampal formation, with a maximum of at least one normalized transcript per million. We chose the threshold before counting peptide matches. The atlas is a separate RNA source. It cannot establish protein presence in these samples. Repeat at ten and without the RNA requirement in [summary.csv](summary.csv).
6. Compare every contiguous candidate fragment of length at least seven to the observed table. Treat I and L as equivalent. For every match check all 93,139 GENCODE protein records and 42,545 reviewed human UniProt sequences including alternatives. Keep a fragment as specific if all matches belong to the candidate gene and the candidate UniProt entry. Count different sequences, including nested fragments. The stricter two-fragment count does not require separate, nonoverlapping positions. For a membrane match require seven or more residues of overlap with a fully specified annotated segment. We use the first occurrence of the sequence in that protein.
7. As a separate check, predict complete trypsin cleavage after K or R except before P. For A this gives lengths of 10, 24 and eight. [target.csv](target.csv) records even short matches in the two references. We reuse the reference fragment predictions of [E040](../peptide/report.md). Matches to published peptide assignments do not assess unassigned spectra.

## Commands

Run in this folder with Python 3.11 or later and curl 7.71 or later. Use a scratch folder outside the repository. The reference downloads can change. Compare the checksums and release versions after a new download.

```sh
set -e
work=$(mktemp -d)
python3 analyse.py "$work"
python3 check.py
```

For offline verification use only the last command. It checks the saved counts and recomputes group totals and fragment counts. It cannot repeat the reference search without the downloads. No individual data or raw archives are needed for that check.

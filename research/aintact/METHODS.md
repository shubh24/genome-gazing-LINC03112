# Reproduce the human brain protein table comparison

20 December 2026. See the [plan](PLAN.md), [results](README.md) and [source paper](https://doi.org/10.1016/j.mcpro.2025.100983). The inputs are the supplementary tables of Fulcher and colleagues, PMC12173667.1, and the GRCh38 A sequence in [E078](../kozak/example.csv). The related human study accession is [MSV000093728](https://massive.ucsd.edu/ProteoSAFe/dataset.jsp?accession=MSV000093728). The separate mouse accession was excluded.

## Commands

Use Python 3.11 or later with the standard library and curl. Run from this folder. Write downloads to a new temporary directory outside Git.

```sh
set -e
w=$(mktemp -d)
python3 fetch.py "$w"
python3 review.py "$w"
python3 check.py
```

[fetch.py](fetch.py) retrieves 8.6 MB from the open PMC archive. [review.py](review.py) verifies the two SHA-256 values before parsing the files. The last command checks the saved counts, calculations, example forms and synthetic sequence controls without a network connection. It does not recalculate all records. Repeat the first two steps to do that.

| Input | SHA-256 |
|---|---|
| [S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12173667.1/mmc1.xlsx) | `4fc4fa6b63cdfe6fee36be4b3490eccf136748a768698089daa5c88bd8be7cf5` |
| [S2](https://pmc-oa-opendata.s3.amazonaws.com/PMC12173667.1/mmc2.xlsx) | `b1af8cc40895915d8b26004f28155aee4ce642d11ca8cb404b6c541a86da98bb` |

## Input selection and limits

The authors measured human dorsolateral prefrontal cortex. They used TopPIC 1.5.4 to match spectra against protein sequences. They report a search of UniProt human UP000005640 dated 29 August 2021. It had 20,371 reviewed entries, 21,980 splice forms and 57,749 unreviewed entries. The search also included scrambled sequences. The authors applied a 1% false discovery rate at gene level in each library group. We did not apply that rate to our comparison of masses.

The authors required signal in at least 50 samples for S1. They required at least six samples across three batches for S2. Consequently a form that occurs in few samples can be absent from both. The publication describes 11,782 forms, of which S1 and S2 together cover 8,302 IDs. We did not test every published identification or examine unassigned spectra here.

The [MassIVE inventory](https://massive.ucsd.edu/ProteoSAFe/dataset_files.jsp?task=0cc67dac2ed74fd0b6ef69d6ae54d8aa) lists a sequence file whose name mentions both UniProt and a short protein library. Its name alone cannot establish which sequences were searched. The inventory also lists 206 TopPIC results archives. The site returned HTTP 429 on the web download route. The FTP request timed out. We could not verify A in the sequence file, search the archives or check the deposited settings. The two published tables were accessible separately. To recreate [the file counts](inventory.csv) without downloading the study files, use `python3 fetch.py "$w" --inventory`. File listings can change.

## Procedure

1. Use the second worksheet of each workbook. Read only the gene, protein accession, annotation group, study form ID, sequence, first and last amino acid positions and reported mass. Remove bracketed modification annotations and parentheses before removing flanking residues. Check all sequences against the 20 common amino acid symbols. Require length equal to the last position minus the first plus one. All rows passed. The eight selected fields agreed for every shared ID. A single amino acid sequence can have multiple forms.
2. Search each row for the complete sequence of A. Count longer sequences that contain A separately. Count a row once if it contains any continuous run of eight amino acids of A. Report both terminal runs and the longest shared run. Repeat after replacing every I with L in both the target and the search table. [Offline tests](check.py) check artificial exact and extended examples and examples with annotations.
3. Use the same neutral residue masses as the earlier [E046 calculation](../brainserca/scan.py). Add 18.010565 Da for water. Compare the absolute difference from each reported mass, divided by the prediction and multiplied by one million. The threshold of 15 parts per million follows the precursor search tolerance of the paper. Table masses may summarize several spectra. This is a screen, not a spectrum assignment. The five extra assumptions add 42.010565 Da for acetylation, 15.994915 Da for one oxygen, both shifts, or remove the first methionine with and without acetylation. We did not search every possible change.
4. As positive controls, use amyloid beta 40 and 42 from [APP, UniProt P05067](https://www.uniprot.org/uniprotkb/P05067/entry), positions 672–711 and 672–713 inclusive. The study reported these peptides. Compare full sequence and unmodified mass. The original authors assigned these forms. They are controls for this table search. They cannot calibrate sensitivity to A.
5. Reuse the [E004 scale and window](../location/README.md). Score each consecutive group of 19 amino acids on the Kyte and Doolittle scale. Keep the highest mean for each chain. Retain its value as an integer sum in tenths until reporting. Compare to 634 divided by 190 for A. Exclude sequences shorter than 19 only from this test. The exact 42-residue comparison targets A's length. The 30–55 group is an exploratory wider range selected after the plan. Each group is a subset of the same data. No membrane location was measured.

These tables and the [earlier searches](../../experiments/E040.md) use the same predicted sequence. The brain data here differ from the FE65 study in E046. A separate analysis of MSV000093728 or mirrors would reuse the same source study.

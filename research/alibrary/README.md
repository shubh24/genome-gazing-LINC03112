# E128 · Did a published screen test A outside its usual RNA?

20 December 2026 · Source review after E001–E127 · [Counts](coverage.csv) · [Code](search.py)

**The library lacked A.** We checked the sequences in Supplementary Table 1 from [Lafranchi and colleagues](https://doi.org/10.1093/nar/gkaf1072). The researchers used a collection of short human coding sequences to test cell growth and drug response in a melanoma cell line. The paper concerns different cells and outcomes from the neural studies. This check cannot tell us whether A works.

## Why we checked

A cell could respond to a peptide after release. It could also respond while a ribosome reads the original RNA. One way to separate the explanations is to look for an existing study in which a cell loses a function and recovers it when the peptide is supplied from a different RNA. [Chen and colleagues](https://pmc.ncbi.nlm.nih.gov/articles/PMC7289059/) reported comparisons of this type for other short reading frames. The Lafranchi screen tested sequences outside their original RNA. It was a first check for an available result. A growth effect alone would not establish the role of A in neurons.

## What the table contains

| Supplementary Table 1 | Sequence entries | Different strings | Entries of length 42 | Exact A | Contains all of A |
|---|---:|---:|---:|---:|---:|
| Library, column C | 11,338 | 11,261 | 136 | 0 | 0 |
| Original sequences, column D | 11,321 | 8,071 | 126 | 0 | 0 |

Column D has 17 entries with a dash. The two columns refer to the same library. Neither includes all 41 amino acids after the first amino acid of A. We also checked B, the overlapping prediction. Its 73 amino acids exceed the length limit for a library entry. No original sequence contained all of B.

The absence of A from the library is a limit on what this study can answer. It does not count as a failure of A to affect cells. We did not analyse cell outcomes. We did not test new samples or resume the rat studies.

## Methods and reproduction

This was an exploratory check of an existing publication. We inspected the column labels before comparing the sequences. We used the exact [human A prediction from E067](../animalstarts/sequences.csv) and [human B prediction from E002](../evolution/frames.csv). The predictions use the hg38 reference. We reused these predictions only. The published library is a new source for this project. Gene names can change. Different DNA sequences can also specify the same chain. We compared amino acid strings. We removed surrounding spaces and a final stop symbol. We checked equality and containment, then repeated containment without the initial amino acid. We excluded missing entries and required the standard amino acid alphabet. We did not test shorter partial matches or substitutions.

Run in this directory with Python 3.11 or later, curl and cmp. The offline check verifies the saved counts and test cases with known matches. The remaining commands repeat the comparison. The program checks SHA-256 for the 4,885,861-byte archive and the 906,212-byte workbook. It reads the workbook directly from the archive. The complete archive is available through [PubMed Central](https://pmc.ncbi.nlm.nih.gov/articles/PMC12596725/).

```sh
python3 check.py
work=$(mktemp -d)
curl -fsSL https://pmc-oa-opendata.s3.amazonaws.com/PMC12596725.1/gkaf1072_supplemental_files.zip -o "$work/table.zip"
python3 search.py "$work/table.zip" > "$work/results.csv"
cmp "$work/results.csv" coverage.csv
```

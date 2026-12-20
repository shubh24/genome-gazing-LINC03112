# Can independent catalogs confirm a completed peptide?

**No catalog in this test contained the complete A or B sequence. The catalog searches cannot exclude either product.** The catalogs have a limited set of candidate sequences.

## New checks

We compared the two human predictions with [GENCODE Ribo-seq ORFs](https://www.gencodegenes.org/pages/riboseq_orfs/) and the [Broad Institute nuORFdb](https://proteomics.broadinstitute.org/nuORFdb/). The last eight amino acids of A include the seven positions after the proposed pause. A match to this end could help us look for evidence of translation beyond position 35.

| Public sequence set | Entries | Entries with any eight consecutive amino acids from A | From B |
|---|---:|---:|---:|
| GENCODE Phase 1 | 7,264 | 0 | 2 |
| Phase 1 peptideins with peptide support | 121 | 0 | 0 |
| GENCODE Phase 2 primary | 10,127 | 0 | 0 |
| Phase 2 comprehensive | 28,359 | 0 | 4 |
| Broad nuORFdb v1.2 protein file | 229,251 | 6 | 7 |

No entry matched the last eight amino acids of either product. The six short matches for A in the Broad file map to chromosomes 1, 6 and 9. None identifies LINC03112. The [short matches](matches.csv) include repeated transcript models. The sets overlap. We counted FASTA entries rather than distinct proteins. We used the v1.2 download address. Some Broad headers still contain a v1.1 label.

A separate coordinate check found 881 entries on chromosomes X and Y in the Phase 2 comprehensive GRCh38 BED file. None overlapped X or Y positions 2,584,026 to 2,584,260 inclusive. This check includes both proposed reading frames. GENCODE used earlier gene annotations in these catalogs. The absence of a model cannot tell us why it was missing.

## What this means

Ribosome profiling can suggest that cells read a sequence. It cannot establish release of a finished peptide. [PeptideAtlas](https://peptideatlas.org/builds/human/) searched for protein evidence for Phase 1 candidates. Both complete predictions were absent from that candidate list. The absence of A or B from the supported subset therefore gives little information. This check did not search all PeptideAtlas spectra. Even a measured terminal fragment would need a check for competing proteins and evidence that the intact product survives. See the [earlier spectrum search](../spectra/report.md).

## Reproduction

Run `python3 scan.py` here with Python 3.11 or later and curl. The script retrieves public reference files into a temporary folder. It reads A from the [saved fragments](../peptide/findings.txt) and B from the [human prediction](../evolution/frames.csv). It searches for complete sequences within longer entries. It also repeats the search with isoleucine and leucine treated as equivalent. The eight-residue comparisons use that equivalence. As a positive control, all 121 peptidein sequences occurred in the Phase 1 set. See the [counts](summary.csv) and [sources and checksums](sources.csv).

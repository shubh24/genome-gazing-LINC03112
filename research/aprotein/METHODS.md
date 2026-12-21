# Reproduce the intact peptide search

20 December 2026. Use Python 3.11 or later and curl. The scripts use the standard library. The [plan](PLAN.md) records the main rule before the search. The later competition, relaxed rules, full permutation and exact control checks are exploratory.

## Inputs and exclusions

- [Fulcher et al.](https://doi.org/10.1016/j.mcpro.2025.100983) report human brain measurements. Their [deposition](https://massive.ucsd.edu/ProteoSAFe/dataset.jsp?accession=MSV000093728) lists 206 instrument files. Direct transfer was unavailable. The public download returned HTTP 429. The [TopRepo inventory](https://www.toprepo.org/rawfiles.html) lists 204 processed files. We did not equate this set with all participants.
- [TopRepo Human version 1.2.0](https://huggingface.co/datasets/TopRepo/Human/tree/333b1d6d5ba66c84053be8c598f42caca053bf6a) provides the human spectrum file and metadata. TopFD converts charged fragment measurements to estimates of neutral mass. We used these estimates and all reported precursor mass alternatives. We did not reconvert the vendor files. This limits detection if the software missed or incorrectly assigned an ion. All study records had CID fragmentation and the metadata listed no fixed cysteine protection.
- The full file contains 39,051,385,745 bytes. We probed ranges for the study label. [fetch.py](fetch.py) locates the study between two other datasets. It downloads 190 consecutive chunks of 64,000,000 bytes each, 12.16 GB total plus small probes. [Hashes](chunks.csv) cover the original bytes. Use external scratch space. Do not put source measurements or participant identifiers in Git.

## Commands from this directory

```sh
set -e
w=$(mktemp -d)
python3 fetch.py "$w"
python3 screen.py "$w"
python3 control_eval.py "$w/selected.json"
python3 competition.py "$w"
python3 permutation.py "$w"
python3 sensitivity.py "$w"
python3 check.py
```

Only the final command is needed for offline checks. Check the counts against [summary.csv](summary.csv). In the original run we verified the source ranges, processed the full stream twice and compared all nine output tables by SHA-256. The tables reproduced exactly.

## Definitions

1. [screen.py](screen.py) rejoins records that cross chunk boundaries. It selects complete MSV000093728 records, checks the spectrum count of every file against [the metadata](source.csv) and checks that a given file and scan occur only once per target. All 204 totals agreed. Of 2,059,870 spectra, 970,984 have a protein accession. An empty accession means TopRepo did not assign a protein. It does not imply an absence of biological material.
2. Reuse the [study table code](../aintact/review.py) for standard neutral amino acid masses. Add water to obtain the intact mass. Form A has mass 4,790.638533 daltons. Add 42.010565 daltons for an acetyl group, 15.994915 for oxygen or both. Treat both changes as occurring at the first residue. Each target has one theoretical mass. If any precursor alternative is within 15 parts per million, keep that spectrum once for this target. The 18,891 selected spectra include the two known control chains.
3. At each possible cut, sum residue masses from the start to the cut for a neutral b fragment. Include any first-residue change. The complementary y fragment contains the remaining residues and water. A peak within 15 parts per million counts as a match. Count each cut only once even with both fragments. Require at least six cuts, two b and two y matches, and one cut within ten residues of each end. These thresholds screen for leads. They are not a validated false discovery rate.
4. [Cut counts](cut_counts.csv) include failures. [Best records](best.csv) rank by cuts, a passing result, balance of b and y, absolute mass error and original order. The best A mass candidate by fragment count had three matching y ions and no matching b ion. We checked the [competing assignments](COMPETITION.md).
5. For each form shuffle only the internal residues, with Python random seed 723110. Retain both ends. The comparison in best.csv holds the chosen spectrum fixed. It misses the effect of choosing the best spectrum. [permutation.py](permutation.py) instead gives each shuffled sequence all the same mass-compatible spectra. Use this latter result to interpret chance matches.
6. [CONTROL.md](CONTROL.md) tests agreement with TopRepo's existing assignments under the same mass filter. [SENSITIVITY.md](SENSITIVITY.md) varies the fragment tolerance and the rule. These checks reuse the same material. They cannot tell whether A was present in a different cell type, developmental stage, processed form or modification state.

# E124 · Does Biever's protein study contain the rat A peptide?

20 December 2026. We know the public study record, file sizes and settings, as well as E067, E072 and E119. The same paper reported a ribosome signal. We have no measurements for the A peptide from this protein project yet.

1. Check PXD016552 and its paper. Confirm the rat hippocampal region, sample groups, study overlap, file integrity and instrument settings. Determine which MaxQuant tables contain assignments and which contain measurements without an assignment.
2. Check E067 and E119 for the rn7 sequence. Search the three predicted pieces and the two products of a missed cut, including methionine oxidation and start acetylation where applicable. Assume the reported fixed cysteine modification. Also count exact eight-letter matches to any part of rat A, with I and L treated as equivalent. Separate sequence labels from direct measurements. Inspect known peptide controls, including short membrane proteins if possible.
3. Search measured neutral masses within the study's 4.5 parts per million window and the five parts per million used in E119. Include unassigned scans. Where available, compare the actual fragmentation pattern with predictions for A and other explanations. Use the E119 rule when the instrument supports it. For a low-resolution ion trap, use the study's fragment tolerance and record controls separately. Set the scoring and sampling plan before looking at these spectra.
4. Report all sources, counts, failures and limits. A single matching mass or fragment cannot establish that the 42 amino acids survive together. The ribosome observation and this related search cannot count as two independent studies of translation.

## Before scoring

The archive starts with evidence.txt. One test will use the theoretical mass of each accepted sequence. A second will use the reported initial fragment scan m/z and charge to calculate the selected neutral mass, allowing up to two isotope steps in each direction. These tests use different measurements. Neither test on assigned sequences covers the entire set of original ions. Keep transfers separate from direct spectra.

Use the six protein accessions in E119 as controls. For each, prefer one scan with a high study score and an unmodified fragment of 8–15 residues. Request controls and one example of each competing assignment or A form before repeats. If many pass, prioritize each different sequence, then each run. Limit the first set to 30 distinct A candidates. Use all candidates if feasible. Keep the earliest entry for repeated requests for the same scan after prioritizing exact sequence hits, closer mass and study score.

Use 50 main peaks, 100 in a second analysis. The ion trap resolution calls for 0.5 Da for the fragment m/z comparison in place of 20 parts per million. Require 60 percent of breaks and at least five, plus 15 percent of intensity as in E119. At this lower resolution require fragment ions from both ends, a better score than the study assignment and a check against 499 fixed-end alternative orders to flag a candidate. Check precursor metadata. Keep any flags provisional. No protein assignment follows from this rule alone.

## Refinement before retrieval of individual spectra

Part of the evidence table showed many more matching initial masses after an isotope adjustment than before it. A different assigned peptide can have a mass near an isotope of A. A match after such a shift is ambiguous. Keep this result as a secondary count. Before scoring, prioritize unchanged measured masses and compatible theoretical assignments, then adjusted masses. Include charges 2–5 in the selection, as the paper specifies. For each of the first 30 selected candidate scans keep the charge and time checks. The partial table does not define the final counts.

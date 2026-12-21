# E113 · Actin and the start of A in motor neurons

20 December 2026. The actin observation in [adult brain fractions](../afractions/README.md) led to this test. [E106](../aneuralfractions/README.md) already reported the masses and alternate sequences in a separate study of motor neurons. We know those assignments and the earlier scores for A. This check reuses the same motor neuron data.

1. Isolate E106 form 5, the first ten amino acids of A with an acetyl group at the start and an extra oxygen on methionine. Keep the original five parts per million window and the same fractions. Count accepted actin, other accepted sequences and unassigned scans. Verify whether the reported actin peptide is unmodified.
2. Recheck the public scan records. Count the number of cell lines that contribute each assignment. Select one actin spectrum per line and fraction by smallest absolute mass error. Include one different accepted sequence per line and fraction by the same rule. Request all unassigned spectra in this window if possible. Use PRIDE PROXI with limited parallel requests.
3. Score the actin peptide and modified start of A against the same spectra. Use E106 rules, then count breaks supported by an ion that distinguishes the two sequences. Where possible, check all other accepted sequences in this window as competitors. Record charge disagreements and missing records. A shared mass does not demonstrate an interaction between A and actin.

## Fallback for a slow archive

The archive transfer stalled before the first four runs were complete. For a fixed subset, take the first four complete raw runs in the published summary order. Request **all** actin, other assigned and unassigned scans at this mass in those runs. If transfer permits, extend this to the first 12 runs to cover all 12 cell lines once. These are lysate samples. Do not infer a fraction effect from the subset. Use the full E106 list to report the study-wide counts, the previous fragment tests on all 71 unassigned scans and the two earlier actin spectra. Keep previous and new spectra separate.

## Coverage update

The archive transfer recovered. The first 12 runs give 89 matches across the 12 lysate samples. We requested all 89 spectra. If the remaining compressed blocks arrive, use the whole study to verify the assignments. For full-study fragment scoring, keep all previously requested pilot scans. Add all remaining unassigned scans and one accepted actin and one other accepted assignment per line and fraction by smallest absolute mass error. Collapse overlaps by raw run and scan number. Report the pilot separately so the extra lysate coverage remains visible.

## Additional interpretation check

Several early spectra repeat the same exact precursor mass within a run. Summarize the number of different combinations of run, charge and reported neutral mass. Also count contributing lines. These are descriptive checks of repetition. They do not identify different molecules. For a stricter exploratory check require the original E106 score, both E102 scores, agreement of the precursor records and at least three breaks with a peak specific to one tested sequence. Apply this rule to all sequences. It follows inspection of the first spectra. It is not a validated identification rule.

## Balanced extension

The server stalled again after 24 runs. These cover the first paired measurements of all 12 lines. Include the first synaptic run for each line. Select all its unassigned scans and one actin and one other assignment by smallest absolute mass error, where available. Keep this selection if both measurements arrive. Do not silently drop scans if the second measurement contains a closer match. The pilot and extension have different sampling rules. Do not compare their detection rates.

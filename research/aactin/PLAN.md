# Can A explain the scans that match an actin fragment by mass?

20 December 2026. The plan uses the existing E102 results. We already know the published assignments and the earlier A scores in a subset. This extension reuses the same brain samples.

1. Use all 299 scan and form pairs within 5 parts per million of E102 form 18. Remove the repeated file label as in E102. Include 183 published actin matches, 54 ELLAVPDNYK matches and 62 scans without an assignment. Check how many are distinct. Verify which scans overlap E102.
2. Request all spectra from PRIDE. Verify the returned identifier and required arrays. Check the charge and selected ion against the scan table as in E102. Keep all available spectra in the counts. Report the subset with matching metadata separately.
3. Compare all three sequences on each spectrum. Use the E102 primary rule with 50 peaks. Repeat with 100 peaks and the wider charge range used in E102. More peaks can reduce the fraction of intensity matched. For a separate relaxed screen, require at least four cut positions and 10% of the top 50 intensity. The usual rule cannot test the four scans with charge 1. Report an exploratory check allowing singly charged fragments on those four.
4. For a possible replacement, require A to pass the main rule, have the highest score, and have matching precursor metadata. Then check the known alternatives, A-specific fragments and 499 rearrangements. Rank the highest A scores even if none pass. An isolated high score cannot establish a sequence. Report the recovery of each known peptide. A separate test will check mixtures.

## Additional checks after the first 35 spectra

None of the first 35 spectra passed for A. While the other requests were in progress, E115 supplied an additional list of reference sequences. Compare all available scans with E115's study-condition candidates for A with both modifications. Select only the candidates with masses within 5 parts per million of the measured mass. Report the best alternative and the exact formula subset separately. Do not change the three-way main comparison. Check the six scans flagged by the separate retention time analysis. These additional checks are exploratory.

## Additional timing check

After the first spectra E114 found a second group of actin assignments near the end of the run. Split the results according to the original scan times, as in E114. Use 0–170 minutes for the main separation and 186–200 minutes for the return to the starting solvent. Compare the fragment evidence for the 142 and 41 actin assignments, respectively. Also inspect the 17 and 45 unassigned scans in these two intervals. These comparisons are descriptive and use repeated observations from the same samples.

# E106 · Test plan

Can public human neuron data distinguish the distribution of A between a cell lysate and a fraction that contains more nerve endings?

Use the final MaxQuant peptide table for [PXD041543](https://www.ebi.ac.uk/pride/archive/projects/PXD041543). The source material is human motor neurons on day 42. The two fractions come from the same 12 cell lines. Pool the lines for this descriptive check. Do not compare diagnoses.

1. Verify the sample groups and the type of peptide evidence. For each fraction, count different sequences with direct tandem mass spectra. Exclude reverse and contaminant matches. Keep a separate check of all reported sequences.
2. Look for all three predicted tryptic fragments of human A. Check for longer matches to A and count the other proteins that contain each fragment. Treat leucine and isoleucine as equivalent.
3. Measure recovery of the small membrane and soluble controls from [E084](../acontrols/README.md). Check markers of nerve endings and soluble proteins. Count both one and two distinct sequences per protein.
4. Report the limits of a search of an existing peptide table. The two fractions overlap. Neither fraction isolates the cell membrane. A missing peptide in a database search cannot establish that A is absent.

Before checking individual proteins, add an exploratory test of the fraction labels. For SYP, VAMP2 and SNAP25, expect a larger relative signal in the synaptic fraction. Use GAPDH and LDHA as cytosolic comparisons. Include ATP2A2 as the calcium pump of interest. Use positive intensities for the same peptide in both fractions of a pair. Divide by all measured direct peptide intensity in that sample. Report paired medians without filling in missing data. An incomplete separation can still yield some soluble controls in both fractions.

## Additional test of masses

The archive also includes the table of all fragmentation scans. Check this table independently of the published sequence list. Use the three predicted fragments of A and both products with one missed cut. Apply fixed carbamidomethylation to cysteine. Include oxidation of methionine and acetylation of the protein start. Compare neutral masses calculated from measured mass-to-charge ratios and known charge. Require an error of at most five parts per million. Use 20 parts per million as an exploratory wider window. Separate conflicting published assignments from unassigned scans. A mass match cannot identify a peptide.

Test retrieval of individual fragment spectra from PRIDE PROXI. Give priority to unassigned matches and positive controls. Include the closest membrane controls with a direct assignment in each fraction. Check fragment evidence against an explicit sequence alternative. If the service cannot return the spectra, report this limit.

## Additional test of fragment peaks

The mass screen gave 120 unassigned scans in the primary window. Request all 120. For each control peptide and fraction with a correct assignment, also request the scan with the smallest absolute mass error. Do the same for accepted alternatives to A, by mass form and fraction. These controls check the fragment scoring method in selected examples. They cannot measure sensitivity.

Before inspecting these spectra, set the following exploratory screen. Compare expected b and y ions to peaks at 20 parts per million. Use peaks at least 1% of the base peak. Require support for at least half of the peptide bonds and a minimum of four. Require more matched bonds than in 99 different shuffles with the same terminal residues. Also report a comparison with 0.1% peak intensity. This screen has no calibrated false discovery rate. It can prioritize candidates for review.

The wider window returned only four additional scans outside the start fragment. As an exploratory check, also request these four spectra. Keep them separate from the main test. Compare each exposed precursor charge with the charge in the public spectrum. For a peptide with fewer than 99 distinct alternative mass orders, use every possible order except the original.

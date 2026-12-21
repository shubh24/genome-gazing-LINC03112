# E112 · Does a second signal remain after we account for actin?

**We found no clear second signal for the modified start of A. A weaker signal could escape this test.** We used the same 82 spectra from [PXD027456](https://www.ebi.ac.uk/pride/archive/projects/PXD027456) as [E111](../aactin/README.md). We stopped collection before retrieving the other 217. Thirteen of the 82 were also in E102. These measurements concern the first ten amino acids of A with two hypothetical chemical changes.

A spectrum is a record of fragment masses and intensities. More than one peptide can contribute fragments. We excluded fragments that two other peptides could explain. One was from actin and the other had the sequence ELLAVPDNYK. The test required evidence of three separate breaks in A, fragments from both ends, and at least one match at 1 percent of the strongest peak or higher.

## What did the measurements show?

Sixty-four spectra had consistent charge and mass information. In these spectra the rule detected actin in all 46 actin assignments. It also detected ELLAVPDNYK in all six of its assignments. The other 12 had no assignment.

- None of the 64 had a remaining singly charged fragment of A among the strongest 100 peaks. This also held for the other 18 spectra. Even with all charges through the initial charge and all peaks, the best match for A had two breaks. In the consistent set, 493 of 499 [rearranged sequences](comparison.csv) scored at least as well in this wider test.
- A separate check allowed the modified methionine to lose a chemical group. Nine of the 64 had a possible match to one break. None showed two in the main check. Only 16 of 499 rearrangements matched or exceeded the total of nine. But five of those nine peaks have a mass that another candidate fragment can also explain. We found [no separate support](shared_loss.csv) for A or that candidate in those five spectra. The count alone cannot establish the sequence. Using all peaks and both charges gave a maximum of four breaks after the loss. In 21 of 499 rearrangements the best score was at least as high. This additional check was one of several comparisons. It never supplied a direct match that passed the main rule.
- Five of the six [unassigned scans at unusual times](../aretention/README.md) were available. No scan passed for A. The two available near minute 71 both failed the charge or mass check.
- Excluding every possible fragment of all 85 [additional candidates](../atwins/README.md) at once left just two predicted signals from one break. That check cannot detect the required three breaks. We do not know which candidates were present.

## Could the method detect mixtures?

We added eight simulated A signals to each of the 64 consistent spectra. With the strongest added signal at 2, 5 and 10 percent of the strongest original peak, the test recovered the pattern in 19, 46 and 64 spectra. These percentages describe peak heights. They do not measure concentrations in tissue.

We also combined spectra of two known peptides in 276 pairs. With the weaker peptide at 10 percent of the stronger peak, we recovered ELLAVPDNYK in only six pairs. When we reversed the strengths, we recovered actin in 13 pairs. At two percent we recovered the weaker peptide in neither direction. The pairs reuse the same spectra. We cannot exclude a small contribution from A.

[Plan](PLAN.md) · [Methods](METHODS.md) · [Coverage](coverage.csv) · [Results](residuals.csv) · [Separate scans](separate.csv) · [Added signals](added.csv) · [Mixtures](blend.csv) · [Additional candidates](specific_ions.csv)

# Search the measured spectra of cultured human neurons

20 December 2026. This is a new calculation on the six public NGN2 mass spectrometry files in PXD035950. We know that the published list of candidate proteins lacked the three main fragments of A. We know the original assignments from the study workbook. We have inspected the instrument settings and the raw file header. We have not scored any spectra from these six files.

## Question and predictions

Can the spectra support any of the predicted pieces of the 42 amino acids of A? Check the first ten letters, 24 middle letters and last eight letters separately. If the cell makes A, peptides could support both ends. Detection of a piece cannot prove that cells release the complete molecule.

- Extend the search to the two possible adjoining pairs and the complete A sequence. The authors cut proteins before measurement. Complete A exceeds their original mass ceiling. The middle and last pieces are also predicted in a longer database entry. Check its different first piece too.
- Test standard cysteine protection, possible oxidation at methionine and possible acetylation of the protein start. Test masses within 20 parts per million after zero, one or two isotope corrections. Repeat with 10 parts per million and no correction. Separate unknown charge spectra.
- Use the strongest 50 fragment peaks. Follow the earlier E042 screen with 0.5 mass unit tolerance for the ion trap. Count distinct cuts. Require at least five, at least 60 percent of possible cuts and at least 15 percent of the intensity of the 50 peaks. Record b and y support. Test the hits against 499 shuffled sequences and compare the best A matches with competing human protein sequences. This is an exploratory search. It cannot estimate a study-wide error rate.
- Positive controls include reported sequences for short thymosins, two ATP synthase subunits and actin. Compare a known small membrane protein, pTUNAR, separately. The original assignment table did not include a separate pTUNAR. We do not assume pTUNAR is present.
- Verify file size, SHA-1 and scan counts. Record downloaded versions, failures and missing data. Report spectrum counts per file. Do not infer population frequency from repeated spectra.

## Extension for tissue samples

After the first NGN2 conversion worked, we added two separate comparisons. Repeat the same search on the three prenatal and five adult cortex materials of the same study. No spectra had been scored when we added these comparisons. The control proteins were selected from the NGN2 material. Do not pool tissues or claim a developmental trend from these file counts.

## Additional chemical check

The first analysis confirmed few precursor matches for the last eight amino acids of A in neurons. The publication uses fixed cysteine protection in its original search. The preparation notes do not specify that step. As a later sensitivity check, test fully protected and free cysteine masses separately. For context, select the ten shortest reviewed proteins with an exact assignment in each of the three published panels and a standard fragment of 8 to 15 amino acids with one cysteine and no methionine. We selected these sequences from the published table before testing their fragment masses.

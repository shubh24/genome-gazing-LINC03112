# E118 · Did the rat hippocampus study detect an intact A peptide?

**We found no convincing evidence of intact rat A in the reported assignments or in either instrument file.** Both files passed the archive checks. They contained 10,970 surveys and 11,051 fragment scans. **This result cannot exclude the peptide.** We used the adult rat hippocampus because the earlier [ribosome study](../../experiments/E072.md) showed a signal in this tissue. The [protein study](https://pmc.ncbi.nlm.nih.gov/articles/PMC5795397/) used different samples. It examined intact proteins from adult male Wistar rats. No comparison at the level of an individual rat is possible here.

## Why we used the rat sequence

We verified the [rn7 reference](reference.csv) for chromosome 20, bases 54,423,437 through 54,423,565. It gives 42 amino acids and a stop. The prediction differs from human A at positions 3, 5, 12, 18, 36 and 42. Two of these changes exchange isoleucine and leucine. The other four account for a mass 46.041864 daltons below that of human A. It predicts a neutral mass of **4,744.596669 daltons** before chemical changes. The mass calculation uses the lightest common isotopes. We also checked an acetyl group at the start, one extra oxygen and both changes together. The study did not establish the strain sequence at this site.

## Reported sequences and masses

We checked all 4,772 rows in the seven workbooks in [PXD005424](https://www.ebi.ac.uk/pride/archive/projects/PXD005424). The two hippocampus workbooks contain 245 and 1,240 rows. A separate workbook of possible alternative proteins includes two more hippocampus rows. This gives 1,487 rows from this tissue. A single measurement can have many assignments.

- No assignment contained even eight consecutive amino acids of rat A. We allowed leucine and isoleucine to substitute for each other because their masses agree.
- No reported mass was within 15 parts per million of any of the [four predictions](targets.csv). The workbooks include only measurements that received assignments.
- In the two main hippocampus workbooks, 344 assignments were 35 to 49 amino acids long. Of these, 72 met the [control rules](METHODS.md). The two extraction methods had seven and 24 different eligible chemical forms. The most water-repelling 19-position stretch among the 344 had a score of 1.78, compared with 3.28 for rat A. This control came from [COX7C](https://www.reactome.org/content/detail/R-RNO-164306), a component of the inner membrane of mitochondria. No listed chain of this size in any region reached the score of A.

## Two close masses

The nearest mass in each hippocampus workbook came from an assignment to thymosin beta-4. The software allowed a wide difference in the total mass if the fragments matched. The indicated 43-residue chain with an acetyl group would weigh 4,960.486319 daltons. We checked a possible shorter form after seeing the assignments.

| Measurement | Observed mass in daltons | Error for A in parts per million | Error for two 41-residue forms of thymosin in parts per million |
|---|---:|---:|---:|
| LHi | 4,744.4137 | −38.56 | +0.42 |
| PH | 4,744.4006 | −41.32 | −2.34 |

Of 989 possible contiguous pieces and chemical forms of this thymosin sequence, two give the same mass of 4,744.411698 daltons. The first contains amino acids 1 through 41 with the acetyl group. The other contains 2 through 42 without it. Mass alone cannot tell these apart. We selected these examples after reading the assignments.

## First extraction method, LHi

The [smaller instrument file](LHi_raw.csv) passed the archive checksum. It contained 7,220 surveys of ions before fragmentation and 2,833 fragment scans. This check included measurements with no reported assignment.

| Check | Rat A, four possible forms | Seven eligible control forms |
|---|---:|---:|
| Survey scans with three peaks at predicted positions | 62 | 2,406 |
| Survey scans that repeated the same form and charge in adjacent surveys | 0 | 1,383 |
| Fragment scans where the selection interval included at least one predicted peak | 285 | 1,243 |
| Of these, scans with the predicted three peaks in the preceding survey | 3 | 253 |
| Of these, scans that also passed the main fragment rule | 1 | 175 |
| Of these 3 and 253, scans that passed the tighter fragment rule | 0 | 148 |

**One weak candidate failed the additional checks.** Scan 8931 had nine apparent cuts for A with an extra oxygen. At the tighter tolerance only one cut remained. Of 999 rearrangements of the sequence, 289 scored at least as many cuts at the main tolerance. No published assignment covered this scan. The instrument selected an ion with charge six. Our candidate required charge five. Only the lightest predicted peak was just inside the selection interval. The upper bound was 953.127563. The peak was at 953.125593, with the next two above the bound. The result does not identify A.

The wide selection interval can contain other molecules. Of the 285 fragment scans, 61 passed the main fragment rule without requiring a matching survey. None had the predicted charge and selected mass together. Requiring the survey removed 60 of these apparent fragment matches. All seven known control forms had matching surveys and passed the main fragment test in their reported scan intervals. These were controls selected from the study's own assignments. They cannot establish the detection rate for A.

[Counts](LHi_counts.csv) · [Results by form](LHi_summary.csv) · [Survey matches](LHi_survey.csv) · [Fragment comparisons](LHi_fragments.csv) · [Close checks](LHi_comparison.csv)

## The close mass in LHi

In scans 2498 and 2520, the acetylated first 41 residues of thymosin beta-4 matched 20 and 34 of 40 possible cuts. At the tighter tolerance the counts were 18 and 33. The second possible 41-residue form had six and nine cuts at that tolerance. Unmodified A had one and zero. Both scans had matching survey peaks for the shorter thymosin forms. Neither did for A. The first 41 residues with an acetyl group explain these measurements better among the three tested sequences. This test cannot tell us why the shorter form was present.

## Second extraction method, PH

The [second file](PH_raw.csv) contained 3,750 surveys and 8,218 fragment scans. We checked the two methods separately. These are two measurements from one study. We cannot count them as two different animals.

| Check | Rat A, four possible forms | 24 eligible control forms |
|---|---:|---:|
| Survey scans with three peaks at predicted positions | 174 | 2,064 |
| Survey scans that repeated the same form and charge in adjacent surveys | 7 | 878 |
| Fragment scans where the selection interval included at least one predicted peak | 845 | 6,062 |
| Of these, scans with the predicted three peaks in the preceding survey | 20 | 811 |
| Of these, scans that also passed the main fragment rule | 20 | 793 |
| Of these 20 and 811, scans that passed the tighter fragment rule | 17 | 643 |

The fragment scans contained many unrelated peaks. A passed the main fragment rule in **771 of 845** scans if we omitted the survey requirement. Of the 20 scans with survey support, one fit two possible chemical forms. In each of the 21 comparisons at least 36 of 999 shuffled sequences matched as many cuts. In none of the 845 scans did the selected mass and recorded charge both match A. A missing charge leaves the choice uncertain.

The main rule with survey support recovered 23 of 24 different control forms in their reported intervals. This included the 47-residue membrane protein COX7C. Of the two 42-residue control sequences, one passed. The other matched 29 cuts in scan 6278 at the tighter tolerance. It had the expected selected mass and charge. Our rule missed it because the preceding survey lacked the required three peaks.

The two scans near 4,744.4 daltons again favored the shorter thymosin sequence. At the tighter tolerance the acetylated first 41 residues matched 32 and 34 cuts. The other 41-residue form matched 19 and 17 cuts. A matched four cuts in each scan. The reported mass, the selected charge and the fragments support the first explanation.

[Counts](PH_counts.csv) · [Results by form](PH_summary.csv) · [Survey matches](PH_survey.csv) · [Fragment comparisons](PH_fragments.csv) · [Close checks](PH_comparison.csv)

## Could many weak peaks give false matches?

We asked this after seeing the PH results. We kept only the ten strongest fragment peaks in each interval of 100 mass units per charge. We used the tighter tolerance. **Across the 23 survey-supported scans in both files, A matched at most two cuts in any scan.** The rule requires at least six. In PH scan 8910 the COX7C control matched nine cuts. None of 999 shuffles did as well. In the four scans near the mass of A, the first 41 residues of thymosin with an acetyl group matched 10 to 15 cuts. A matched zero.

The missed 42-residue control made us check every scan with a close selected mass, even without the expected survey peaks. In LHi we found none. In PH there were 14. Two had a different charge. Twelve had no charge assignment. None matched more than two cuts among the strong peaks.

- Only one of the 14 also had the three predicted peaks in the preceding survey. The selected mass in scan 3734 was within 2.48 parts per million of a form of A with one more oxygen. The charge was unknown. This scan contained 4,966 fragment peaks. Nine cuts matched at the tighter tolerance. Zero matched in the 156 strong peaks.
- Seven scans in the same part of the run selected a mass near 953.123 per charge, including scan 3734. Only one of their surveys matched all three isotope positions expected for charge five. The [local peaks](PH_spacing.csv) in survey 3733 include many spacings near 0.04. Charge five predicts spacing near 0.20. Other ions can contribute to this signal. We could not identify the source.
- The stronger peak filter also lost some known proteins. Among controls with a matching survey, selected mass and charge in their reported intervals, four of seven forms passed in LHi. Ten of 21 passed in PH. The control that failed the first survey requirement still had 13 cuts among strong peaks in scan 6278.

[Specificity test in LHi](LHi_specificity.csv) · [Specificity test in PH](PH_specificity.csv)

## Could the lightest isotope be too weak?

We also allowed any three consecutive peaks among the first six possible isotope positions. We required the same form and charge in two consecutive surveys. LHi had seven qualifying pairs and PH had 35. Four small shifts in the predicted masses gave 8 to 293 pairs in LHi and 48 to 195 in PH. These comparisons can contain unrelated real peptides. No LHi fragment scan after a pair covered a predicted peak. In PH ten such scans did. None passed the strong peak check. We used the same measurements for all of these checks.

[LHi counts](LHi_neighbors.csv) · [LHi pairs](LHi_pairs.csv) · [LHi fragments](LHi_paired_fragments.csv) · [PH counts](PH_neighbors.csv) · [PH pairs](PH_pairs.csv) · [PH fragments](PH_paired_fragments.csv)

## Could this method detect other short membrane proteins?

We also checked [nine rat proteins](membrane.csv) with a membrane annotation in UniProt. We do not know if these adult rat samples contained them. Only phospholamban had a more water-repelling 19-residue stretch than A. UniProt reports it in heart. None of the study's [reported sequences](membrane_assignments.csv) matched even eight consecutive residues of any of the nine proteins. In the original scans, just one comparison had the expected survey, selected mass and recorded charge. It was OST4 in PH scan 1591. Only one cut matched at the tighter tolerance. Four additional membrane comparisons had few shuffles with equal or higher scores. They had no matching selected mass and each matched at most one cut among the strongest peaks.

The COX7C result shows that the instrument could detect one small membrane protein. Its sequence is less water-repelling than A. The study gives no measure of how much A would survive extraction. We cannot infer if rat cells make A, if it stays in a membrane or if it has a function.

[LHi membrane comparisons](LHi_membrane.csv) · [LHi fragment scans](LHi_membrane_fragments.csv) · [PH membrane comparisons](PH_membrane.csv) · [PH fragment scans](PH_membrane_fragments.csv)

[Plan](PLAN.md) · [Methods](METHODS.md) · [Assignment counts](assignments.csv) · [Controls](controls.csv) · [Close alternatives](alternative.csv) · [Offline check](check.py)

# E119 · Do rat hippocampal samples contain a piece of A?

**We found no convincing fragment of A in the rat neurons we checked.** The hippocampal slices had 158 measurements at a compatible mass without an accepted sequence. We could not check their smaller fragments. These measurements remain unresolved.

The [rat ribosome signal](../../experiments/E072.md) motivated this search. These are other studies. We could not link them to the same samples as the ribosome studies. We have no measurement of the amount of RNA containing A in these protein samples.

## What did we look for?

We confirmed the [rn7 prediction](../animalstarts/sequences.csv) against the rat DNA. Rat and human A differ at six of 42 positions. Trypsin, an enzyme that cuts proteins into pieces, would give these three main fragments.

| Positions | Rat | Human | Differences |
|---|---|---|---|
| 1–10 | MQPLVSPVTK | MQSLISPVTK | 3, 5 |
| 11–34 | ALLVALFVFAILLILYVILWYICR | AILVALFIFAILLILYVILWYICR | 12, 18 |
| 35–42 | DADCDHGL | DVDCDHGI | 36, 42 |

The middle piece includes the proposed membrane segment. The final piece includes the change from valine to alanine at 36. We checked these three pieces and two longer pieces that could remain if the enzyme missed one cut. With possible chemical changes, the test covered 11 forms.

None of these sequences occurred in 59,313 peptide rows with direct fragment measurements across three published tables. Rows in different tables can represent the same sequence. The 31,562 rat reference entries supplied with the slice study also lacked each predicted piece. Searching only the reported names could therefore miss A.

## Rat neuron cultures

[PXD088924](https://www.ebi.ac.uk/pride/archive/projects/PXD088924) used hippocampal neurons after ten days in culture. The study collected proteins with an antibody against PRG1 or a control antibody. Each condition had a run with and without extra calcium. This procedure can lose proteins outside the selected material. Its recovery of A is unknown. Four runs do not establish four independent animals.

We screened 141,225 usable scans from 151,089. **All 39 compatible masses were for the first piece.** We obtained the smaller fragment measurements for all 39 scans. The other two main pieces and both longer pieces had zero mass matches.

| Original study result | Scans | Passed for A | Passed for the other suggested sequence |
|---|---:|---:|---:|
| Accepted another sequence | 30 | 0 | 25 |
| No accepted sequence | 8 | 0 | 3 |
| Artificial comparison sequence | 1 | 0 | 0 |

A matched at most three of nine possible cuts. We required six. The other suggestion scored higher in all 39 comparisons. Eleven of these other suggestions also failed the main test. Their identity remains uncertain. Using 100 peaks instead of 50 gave no additional support for A.

The most common alternative was AVVIVDDRGR. It passed in ten of 12 scans. Both NONO and SFPQ contain this sequence in the rat reference. We cannot distinguish them with this piece. Another sequence, KWDLSELPK from DDX17, passed in five of five. The [actin piece](actin.csv) from the previous human test is 3.995 mass units heavier than the closest rat A start form.

### Did the test find known proteins?

We selected up to one strong accepted fragment per protein in each neuron run. The test recovered 11 of 15.

| Comparison protein | Length in amino acids | Neuron spectra that passed | Slice runs with an assigned fragment |
|---|---:|---:|---:|
| ACTB | 375 | 2 of 4 | 32 of 32 |
| GAPDH | 333 | 4 of 4 | 32 of 32 |
| ATP5ME | 71 | 3 of 3 | 32 of 32 |
| ATP5MF | 88 | 2 of 4 | 32 of 32 |
| UQCR11 | 56 | No eligible assignment | 17 of 32 |
| TOMM7 | 55 | No eligible assignment | 0 of 32 |

The last four are membrane protein comparisons. The two shortest lacked direct assignments in the neuron table. Even these two are longer than A. The selected controls cannot tell us how often the test would recover A.

## Hippocampal slices

[PXD040890](https://www.ebi.ac.uk/pride/archive/projects/PXD040890) studied [rats aged 21 to 28 days](https://pmc.ncbi.nlm.nih.gov/articles/PMC10135248/). Each sample combined four tissue slices from one animal. We used all 32 runs across treatments. We did not infer the number of independent animals or compare treatment effects.

| Set | Usable combined scans | Compatible masses | Accepted other sequence | No accepted sequence |
|---|---:|---:|---:|---:|
| MP | 667,837 | 138 | 53 | 85 |
| NM | 579,469 | 179 | 106 | 73 |
| Total | 1,247,306 | 317 | 159 | 158 |

Again, only the first piece matched by mass. The study combined several instrument readings into some scans. Of the 158 unassigned scans, 58 combine two to six precursor identifiers. The scan tables lacked the individual peaks needed to identify A. The [methods](METHODS.md) give the access limits. We cannot count any of these masses as fragment identifications.

**Interpretation.** This is a limited test for pieces of a predicted rat peptide. It cannot establish whether a rat ribosome finishes A, whether an intact chain survives, whether A enters a membrane or whether human neurons make it.

[Plan](PLAN.md) · [Checksums](sources.csv) · [Peptide rows](tables.csv) · [Sequence checks](reported.csv) · [Neuron masses](masses.csv) · [Fragment counts](summary.csv) · [Other sequences](alternatives.csv) · [Slice masses](slice_forms.csv) · [Offline check](check.py)

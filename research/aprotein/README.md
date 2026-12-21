# Can the brain measurements identify the complete 42-amino-acid peptide?

20 December 2026 · [Plan](PLAN.md) · [Methods](METHODS.md) · [Primary counts](summary.csv) · [Controls](CONTROL.md) · [Closest matches](COMPETITION.md) · [Changes to the test](SENSITIVITY.md)

**We did not detect convincing evidence of intact A. The measurements cannot exclude it.** We checked 2,059,870 spectra from 204 human brain files. This is a new analysis of the same study as [the earlier table check](../aintact/README.md). The two checks use overlapping material.

## What is A?

If a ribosome starts at A in the reference RNA and finishes, the predicted chain has 42 amino acids. Each letter below represents one amino acid.

```text
MQSLISPVTKAILVALFIFAILLILYVILWYICRDVDCDHGI
```

The [predicted membrane segment](../location/README.md) covers positions 11 to 29. A completed peptide could leave the ribosome and stay in a membrane inside the cell. Release from the ribosome does not imply that the cell sends it outside. Detecting an intact chain would address whether it exists. It would still leave its location, stability and function open.

## What we measured

A mass spectrometer records a pattern of peaks called a spectrum. The [original study](https://doi.org/10.1016/j.mcpro.2025.100983) measured whole protein forms and then broke them into fragments. We searched the [TopRepo measurements](https://huggingface.co/datasets/TopRepo/Human) directly. The search included 1,088,886 spectra without a protein assignment. It did not require A to appear in the original protein list.

First we asked whether a measurement included the expected mass of the intact chain. Then we checked whether fragments matched at least six different cuts along that chain, with evidence from both ends.

| Prediction | Spectra with a compatible mass | Most matching cuts in one spectrum | Passed the fragment test |
|---|---:|---:|---:|
| A | 100 | 3 | 0 |
| A with an acetyl group at the start | 75 | 1 | 0 |
| A with an extra oxygen at the start | 53 | 2 | 0 |
| A with both changes | 36 | 1 | 0 |
| Known control, amyloid beta 40 | 5,210 | 27 | 438 |
| Known control, amyloid beta 42 | 13,417 | 36 | 954 |

These are counts of spectra. Repeated measurements can come from the same sample. A pass alone would require additional confirmation.

## How we checked the result

- **A competing explanation.** Two spectra gave two or three possible cuts for A. The known brain protein neurogranin matched six and eight cuts in the same spectra. The stronger of these A matches had only one cut left after removing shared peaks. A form with extra oxygen matched two cuts in a spectrum where a known amyloid precursor fragment matched ten. [Competition check](COMPETITION.md).
- **Chance matches.** Among 999 rearrangements of A, 168 matched at least three cuts somewhere in the same set of 100 spectra. A score of three is unremarkable when we count the full search. The [permutation table](permutation.csv) also covers the modified forms.
- **Weaker requirements.** Even when we widened the fragment mass tolerance and asked for only four cuts with one match from each direction, no A candidate passed. [Sensitivity check](SENSITIVITY.md).
- **Missed controls.** The test recovered 392 of 2,935 spectra assigned to unmodified amyloid beta 40 and 868 of 9,372 assigned to unmodified amyloid beta 42 within their mass windows. A rare molecule might produce too few informative spectra. [Control details](CONTROL.md).

## What to do next

We would prioritize measurements from developing human neural cells that retain small membrane proteins. A useful test would first recover similarly small membrane proteins in those same samples. The [neural study](../aneural/README.md) supplied search lists that lacked A. Its original spectra merit a direct search with A included, especially for the start and end [fragments](../aidentity/README.md). Finding an end fragment could show that the cell made that part of the chain. It would not prove that a complete peptide survived or had a function.

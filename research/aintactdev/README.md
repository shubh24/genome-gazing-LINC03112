# Does a human neuron culture show the complete 42 amino acids of A?

20 December 2026 · [Plan](PLAN.md) · [Methods](METHODS.md) · [Measurements](coverage.csv) · [Controls](controls.csv)

**We found no convincing match for A in 90,564 spectra from two types of human neurons grown from stem cells.** Seven measurements had a mass consistent with a possible form of A. None had enough matching fragments.

## What makes this test useful?

[Kirwan and colleagues](https://pmc.ncbi.nlm.nih.gov/articles/PMC6197775/) measured peptides in human neural cultures. They used no enzyme to cut the proteins into small pieces before analysis. This makes it possible to search for the complete 42-amino-acid chain. The earlier [human brain screen](../aprotein/README.md) used different tissue and data.

We searched the original lists of measured peaks from [PXD008795](https://www.ebi.ac.uk/pride/archive/projects/PXD008795). A spectrum records a set of charged fragments. We compared each spectrum to A, including those without a published protein assignment.

| Cell type and source | Files | Spectra | Mass compatible with a form of A | Passed the fragment test |
|---|---:|---:|---:|---:|
| Cortical neurons, WA09 | 4 | 56,167 | 5 | 0 |
| Hypothalamic neurons, HUES9 | 2 | 34,397 | 2 | 0 |

These are two human embryonic stem cell lines. The six instrument files do not represent six people. The study used different extraction procedures for the two cultures. The counts cannot establish a change during development.

## What happened to the seven possible matches?

- Two hypothalamic spectra had the expected mass of A without chemical changes. Each had fragments that matched only two positions in A. We required six or more positions with evidence from both ends.
- Four cortical spectra matched a form with changes on the two cysteines and one extra oxygen. In two cases the authors reported part of stathmin 1. Its sequence matched **16 and 19 positions**. A matched two positions in each case. [Compare the assignments](competition.csv).
- A fifth cortical spectrum matched the mass with an extra oxygen alone. This assumption differed from the authors' search setting. It matched five positions in A. Of 999 random changes in amino acid order, 657 matched at least five. A tighter mass tolerance left only two matches.

We found no [reported sequence](sequences.csv) with eight consecutive amino acids of A. See the [tested forms](targets.csv) and [all candidate spectra](candidates.csv).

## What can we learn from the controls?

The study reported 61 spectra for other peptides of length 42. These represented eight different chains in cortical neurons and seven in hypothalamic neurons. Our test recovered 60 of those spectra. Each of the 60 scored above all 99 random orders of its own chain. The method also recovered 65 of 65 assigned spectra for beta endorphin in hypothalamic neurons. Repeated measurements of the same chain count as separate spectra.

The simple fragment test alone was permissive. It accepted 2,468 of 6,039 random orders for the 42-amino-acid controls. At a tighter tolerance it accepted 279. The same 60 measured controls passed and exceeded all their random orders at both tolerances. No spectrum for A passed even the more permissive test. [See the control checks](specificity.csv).

The controls are peptides the authors could already identify. No reported neural chain had a 19-amino-acid segment as water-repelling as the [predicted membrane anchor of A](../location/README.md). We do not know whether the samples contained enough of the right RNA, or whether the preparation retained a chain like A. This result cannot exclude a rare product, a different chemical form, a membrane-bound product or a chain that breaks down quickly.

## Separate check of published adult tissue assignments

The same study includes measurements from adult brain tissue. The [five identification files](adult_tables.csv) list assignments for 22,050 spectra. There are 5,333 [different reported chains](adult_chains.csv), including 92 of length 42. No reported chain shared eight consecutive residues with A. The adult peak downloads were incomplete. This check covers existing assignments only. The adult counts do not enter the neuron comparison.

# E101. Did human neurons or brain tissue contain pieces of A?

20 December 2026 · [Plan](PLAN.md) · [Methods](METHODS.md) · [Counts](summary.csv) · [File checks](coverage.csv)

**We found no reliable match for A in 324,394 usable measurements.** This result leaves the peptide question open. The instrument recorded few possible matches for the last piece of A. It recorded none for the middle piece.

[Duffy and colleagues](https://doi.org/10.1038/s41593-022-01164-9) cut proteins into pieces before they measured them. Their [original search lists](../aneural/README.md) did not include A. We used the [14 original instrument files](https://www.ebi.ac.uk/pride/archive/projects/PXD035950) and added A to our own search. This is a new calculation on the same study. The separate [database search](../areader/METHODS.md) reuses the six neuron files.

## What the instrument could see

A has 42 amino acids. A complete cut with the enzyme trypsin can give three pieces.

| Piece | Amino acids | Sequence |
|---|---:|---|
| Start | 1–10 | MQSLISPVTK |
| Middle | 11–34 | AILVALFIFAILLILYVILWYICR |
| End | 35–42 | DVDCDHGI |

The instrument measures the mass of a piece. It breaks the piece into smaller fragments and measures those too. We call the list of fragment measurements a spectrum. The first mass tells us which pieces could fit. The pattern of smaller fragments helps us check the order of the amino acids.

| Material | Files | Spectra with fragments | Start mass pairs | Middle mass pairs | End mass pairs | A spectra that passed |
|---|---:|---:|---:|---:|---:|---:|
| Neurons grown from stem cells (NGN2) | 6 | 193,595 | 477 | 0 | 6 | 0 |
| Prenatal brain cortex | 3 | 85,263 | 141 | 0 | 0 | 0 |
| Adult brain cortex | 5 | 45,536 | 111 | 0 | 0 | 0 |

A mass pair means one spectrum and one possible chemical form of a piece. Several forms can have similar masses. These figures do not count cells, people or molecules. We excluded 2,360 of 326,754 records because they had no fragments. One was scan 35855 in NGN2_87927. The other 2,359 were in prenatal files.

No mass matched either pair of adjoining pieces or all of A. Uncut A exceeds the original search limit of 4,600 daltons. We removed this limit in our search. The experiment still used trypsin. An intact molecule would have to survive that step. We also tested the different start of a [longer proposed protein](../aidentity/README.md). No spectrum passed for that start.

## Why we rejected the closest match

The [best prenatal spectrum](best.csv) came from scan 4556 in prenatal_cortex_87492. The fragments matched six of the nine possible cuts in the start piece. Three checks make this result weak.

- The matched peaks accounted for only 10.3% of the signal in the strongest 50 peaks. Our minimum was 15%.
- We rearranged the same amino acids 499 ways. In 53 cases the new sequence scored at least as well. Our limit was four.
- A [different human sequence](competition.csv), KLNMDSKER, had a higher score. The score alone cannot identify that sequence either.

The best start matches in NGN2 and adult tissue each had only four of nine cuts. An alternative sequence scored higher in each case. A [tighter mass check](narrow.csv) left 197, 68 and 57 possible start pairs in the three groups. None passed. No end pairs remained.

## How well did the test work?

The following counts show spectra that passed for [known control proteins](positive_controls.csv). A piece can occur in more than one protein. Each count tests our ability to find a sequence. It cannot establish which complete protein supplied the piece.

| Control | NGN2 | Prenatal | Adult |
|---|---:|---:|---:|
| ATP synthase subunit P56385 | 12 | 2 | 1 |
| ATP synthase subunit O75964 | 65 | 5 | 23 |
| Thymosin P63313 | 298 | 15 | 0 |
| Thymosin P0CG34 | 16 | 6 | 0 |
| Actin P60709 | 197 | 99 | 391 |
| Separate comparison with pTUNAR | 0 | 0 | 0 |

We found signals for five control groups in NGN2 and prenatal tissue. In adult tissue, three control groups passed. The short membrane protein pTUNAR also gave no match. We do not know how much pTUNAR these samples contained. The controls cannot tell us how easily this method could find a rare peptide like A.

One chemical treatment can change the mass of cysteine, an amino acid in the middle and end pieces. We [repeated the test](cys_summary.csv) without this mass change. We found one extra possible end match in NGN2. It had zero matching cuts. The other pieces that contain cysteine still had no mass matches. One of [11 control pieces](cys_controls.csv), LLCGLLAER, passed in [seven spectra](cys_hits.csv) from all six NGN2 files only without this mass change. Its score exceeded all [alternatives tested](cys_competition.csv). We cannot infer the chemical state of A from this one control.

## What remains open

The present data cannot distinguish a rare stable A molecule from one that disappears quickly. The data also cannot show whether the cell completes A. The strongest next test would first show that a known amount of A survives sample preparation and gives a measurable signal. A comparison with an uncut reference would help test whether both ends occur on one molecule.

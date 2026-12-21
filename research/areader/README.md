# E107 · Does a second search find A when it competes with human proteins?

20 December 2026 · [Plan](PLAN.md) · [Programs, inputs and commands](METHODS.md) · [Counts](counts.csv) · [All candidate calls](candidates.csv) · [Controls](controls.csv)

**We found no reliable fragment of A.** We added A, B and a [longer prediction](../aidentity/README.md) to 20,414 reviewed human proteins. Sage compared the predicted fragments with the original measurements. We required a top match that passed the error checks for both the spectrum and its peptide. A spectrum records a pattern of charged fragments. The same peptide can produce many spectra. All searches here reuse other tests' samples.

## Cultured human neurons

These six NGN2 runs from [PXD035950](https://www.ebi.ac.uk/pride/archive/projects/PXD035950) are the same 193,596 records as in [E101](../aneurons/README.md). One had no peaks. The enzyme used in the study usually cuts A into three pieces. Two of them contain cysteine. Chemicals used in sample preparation can change the mass of this amino acid.

| Assumption for cysteine | Accepted spectra | Spectra with cysteine | Different sequences with cysteine | Membrane controls up to 100 amino acids with a unique fragment | A |
|---|---:|---:|---:|---:|---:|
| Published setting, +57.021464 daltons | 36,088 | 7 | 1 | 30 of 149 | 0 |
| No change | 35,560 | 11 | 4 | 30 of 149 | 0 |
| Possible gel reaction, +71.037114 daltons | 37,025 | 582 | 94 | 31 of 149 | 0 |

These are three searches of the same measurements. **The extra cysteine matches occurred in all six files.** In the third search 572 of 582 had at least ten matching peaks. The study used a gel. A [reaction with acrylamide](https://pmc.ncbi.nlm.nih.gov/articles/PMC4959781/) is a possible explanation. We chose this third test after seeing the first two results. We did not measure the chemical change directly. The estimated error applies across each search. It can differ in this small subset.

No A fragment ranked first. B ranked first in two spectra under each setting. Both failed the error checks by a wide margin. Each peptide q value was above 0.82. Our cutoff was 0.01. The two calls repeated across settings.

We recovered unique pieces of PIGBOS1, NDUFB1, ATP5MK and TOMM7. These four were the only matches among 30 membrane controls of 60 amino acids or fewer. We missed all five controls at or below 42 amino acids. We also missed pTUNAR. Protein abundance in these cultures is unknown.

A second limit is the very water-repelling middle section. With the published cysteine setting, 657 distinct accepted peptide sequences had at least 19 amino acids. None contained a run of 19 as water-repelling as positions 11–29 of A. The other two settings also had zero such runs. Even the most favorable way of resolving the two equal-mass amino acids did not change this result. See the [score comparison](water.csv). This limits the evidence against a short membrane peptide.

### Did the possible gel change reveal the end of A?

In a follow-up [mass check](precursors.csv) the original setting reproduced the six possible end matches of E101. With the gel setting we found **seven** possible masses for the last eight amino acids. These occurred in a single file. [All seven spectra](tail.csv) matched only one of the seven possible break positions. We required at least five. Neither setting gave a possible mass for the isolated middle fragment or the complete chain. These seven measurements are different from the seven possible whole-chain masses in [E103](../aintactdev/README.md).

## Check of one adult brain fraction

The [paired test](../afractions/README.md) compared the original measurements from ten brains. We attempted a second search on the pellet and liquid from one of these brains. The liquid file (F7) passed the archive checksum. The pellet file (F3) had the expected size, but its checksum differed after multiple transfers. We excluded it from the Sage search. The measured masses and independently retrieved spectra in E102 remain available for the paired comparison.

The verified F7 file contained 54,794 fragmentation spectra. Sage accepted 25,835 assignments, including 5,743 with cysteine. It recovered unique pieces of both soluble controls, GAPDH and LDHA. It found no unique piece of the 149 membrane controls. Neither A nor B had a first place match. **The liquid alone cannot tell us whether A stays with membranes.**

# Could another protein explain scan 3760?

**One possible TUNAR match remains unconfirmed.** This is an additional calculation on the [human brain data](../brainserca/METHODS.md). We chose it after the first search, so it is an exploratory check. The measurement comes from an APP control preparation. It cannot establish an association with SERCA2.

## Measurement

Scan 3760 in OVII03997.mgf had charge 3 and a mass to charge ratio of 407.85623. The proposed fragment is VITSENDEDR. This assignment assumes loss of the initial methionine, acetylation of the new start and a two-unit isotope correction. At a fragment tolerance of 0.30, six of nine possible cuts had a match. These peaks carried 25.69% of the intensity in the 50 strongest peaks. At 0.15, three cuts matched and the intensity fell to 11.79%. We included the tighter tests to show sensitivity. They do not replace the instrument settings. See [tolerance.csv](tolerance.csv).

## Expanded search

We searched the same 42,545 reviewed human sequences as the [HeLa analysis](README.md). We considered any continuous fragment of six or more amino acids that fit the mass. We skipped reference records with letters outside our mass table. Trypsin normally cuts after K or R unless P follows. We allowed fragments with two, one or zero expected ends. A protein end also counts as an expected end. This search ignores how likely each cut is.

We allowed a 25 parts per million mass difference, zero to two additional isotope units, a fixed cysteine modification, optional acetylation at any fragment start and oxidation of up to one methionine. We excluded the proposed sequence and its leucine or isoleucine equivalents. We counted each sequence, modification pattern and number of expected ends once. Different groups can contain the same underlying sequence. We used the same 0.30 fragment tolerance as in the primary brain search.

| Expected ends | Candidate forms | Higher score | Higher score and passed cut and intensity rules |
|---|---:|---:|---:|
| Two | 1,427 | 0 | 0 |
| One | 27,748 | 1 | 0 |
| Zero | 146,009 | 0 | 0 |

The only higher score was 1.02098 for DRKEDAKGME. It explained 13.21% of intensity. The minimum was 15%. This alternative also requires acetylation at an internal fragment start and an unexpected end. The proposed TUNAR score was 0.92356. Neither score identifies the source with confidence. The [best alternatives](best.csv) and [counts](expanded.csv) compare this single spectrum. They do not estimate how often chance matches occur in a search across many spectra or targets.

## Reproduction

Run in this directory after the [reference download](README.md#repeat-the-analysis) and the [brain file downloads](../brainserca/METHODS.md). Set the directory variable to the location of the brain peak lists. The script verifies the file checksum before reading the scan.

```sh
python3 alternative.py ../peptide/human.fasta.gz "$brain_dir"
```

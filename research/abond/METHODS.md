# E109 methods

20 December 2026. The source key is `neuralintact`. See the [plan and later change](PLAN.md). We knew the E103 results before this test.

## Source and selection

We inspected [Kirwan et al.](https://doi.org/10.1016/j.molmet.2018.08.006), Table 2, the extraction and instrument methods, and the supplement. We used the following copies.

| File | SHA-256 |
|---|---|
| [Article XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC6197775.1/PMC6197775.1.xml) | `15250d301b932400c740cbf149d7da2e9e40cc8b2b9f4041ba4b5328040a0b39` |
| [Supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC6197775.1/mmc1.docx) | `c29ab693b4040c9ff373b44af64d68155481ecfdda97864560f82be69409f44b` |

The HUES9 preparation used guanidine hydrochloride and acetonitrile. We found no explicit reduction step to break disulfide bonds. The general search description specifies a fixed addition to cysteine. This addition is called carbamidomethylation and adds 57.021465 Da per cysteine. The deposited WA09 cortical search requires this addition. The HUES9 search does not require it. The two searches reported 1,977 and 594 distinct chains respectively. Of these, 15 and 19 contained cysteine. Only WA09 had chains with two or more cysteines.

These settings describe the software. They cannot establish the chemical state of the samples. We used the two HUES9 runs for an exploratory test. We excluded WA09 peaks and all adult tissue. The preparation could have lost the peptide, broken a bond or created a new one.

We took four files from the [PRIDE archive](https://ftp.pride.ebi.ac.uk/pride/data/archive/2018/08/PXD008795/). The [E103 manifest](../aintactdev/inputs.csv) gives the exact sizes and checksums.

- `17112305.mgf` and `17112306.mgf` give the selected ion masses, charges and fragment peaks.
- `POMCNEURONGuHCL.mzid.gz` gives the HUES9 search settings and assignments.
- `CORTEXneuronsACN.mzid.gz` gives the WA09 settings and assignments for comparison only.

## Mass test

We used the E103 prediction `MQSLISPVTKAILVALFIFAILLILYVILWYICRDVDCDHGI`. The neutral mass without a bond is 4790.638533 Da. The disulfide removes two [hydrogen atoms](https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ele=1), or 2.015650 Da. We added no blocking groups to cysteine. We tested oxidation of the first methionine (+15.994915 Da), acetylation of the start (+42.010565 Da), both, and neither.

The Q Exactive Plus scanned mass divided by charge from 400 to 1,600. For A with the bond alone, charges +3 through +12 fit this range. At charge +5 the value is 958.731853. The instrument selected up to ten ions per scan. The files contain selected ions only. We did not search the full scans.

We subtracted the proton mass of 1.007276467 Da from the observed mass per charge. We multiplied the result by the reported charge. For each target we accepted a difference of at most 10 parts per million from its predicted mass. The primary test used the lightest common isotopes. We then repeated the search with one or two [carbon isotope](https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ele=6) increments of 1.003354835 Da. These extra tests concern selection of the starting ion. We did not verify a series of isotope peaks. We kept the original fragment masses.

## Fragment test

A b ion retains the start of a chain. A y ion retains the end. We modelled one cut with the sulfur bond intact. A cut after position 33 through 37 leaves the fragments connected. We excluded those five cuts. At each of the other 36 cuts we subtracted 2.015650 Da only from the fragment with both cysteines. This is the y ion for cuts before position 33 and the b ion for cuts at or after 38. The columns in [candidates.csv](candidates.csv) give positions of cuts from the start. One matched y ion at cut 22 could retain the bond. This match alone cannot locate it. We did not model [breaks of sulfur bonds or multiple cuts](https://pmc.ncbi.nlm.nih.gov/articles/PMC9278810/).

We used fragment charges +1 and +2 up to the reported charge. We matched peaks to predictions in order of increasing absolute mass error. Each peak and predicted ion could match once. We used a tolerance of 0.05 in mass per charge and repeated at 0.01. We required at least six distinct cuts, at least two from each ion series and one within ten positions of each end.

We compared each candidate to 999 random orders of A. We kept both ends and both cysteines fixed. The random seed was 109. At 0.05, 882 and 742 orders matched at least as many cuts as A. At 0.01, A matched one and zero cuts. These comparisons do not estimate a false discovery rate.

## Controls and checks

We used [E103](../aintactdev/analyze.py) to read the spectra and the first rank assignments that passed the authors' threshold. Of 1,989 assigned spectra, 100 had one assignment to a chain with one cysteine. We used the reported modifications and the E103 linear fragment model. Of 100, 99 passed the mass test and 97 passed both tests. This checks ordinary peptide recovery. It cannot show recovery of a peptide with an internal bond.

The offline check verifies all four masses. It checks conservation of mass for each allowed cut and both fragment charges. For each form the software recovered all 36 cuts from simulated peaks and none from an empty list. The check also compares the two close mass signals with the E103 records. We corrected the output path after an initial run wrote two tables to the E103 folder. We restored those tables, verified both tests and repeated this calculation.

## Reproduction

Run these commands in `research/abond`. Use Python 3.11 or later and curl. We used Python 3.13.5 and the standard library. Keep the adjacent `aintactdev` and `aintact` folders. The download uses about 90 MB. The analysis replaces the four CSV files in this folder.

```sh
w=$(mktemp -d)
python3 get.py "$w"
python3 analyze_bond.py "$w"
python3 check.py
```

For an offline check, run only `python3 check.py`. Remove the temporary files after verification.

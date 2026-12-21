# How to repeat the fraction test

20 December 2026 · [Results](README.md) · [Decision log](PLAN.md)

## Source data

[PRIDE PXD027456](https://www.ebi.ac.uk/pride/archive/projects/PXD027456) has 70 RAW files. The [study](https://pmc.ncbi.nlm.nih.gov/articles/PMC9123841/) used ten human angular gyrus samples after death. Five came from controls and five from people with Alzheimer’s disease. We combined the groups to test detection. We did not make a disease comparison. Each brain contributes one run in each of seven fractions. The first six are pellets. Fraction 7 is cytosol. There is no direct test of membrane insertion.

- We reused [E085](../amembrane/README.md) for the study settings, reference sequences and selection of controls. This is a new analysis of the same experiment. The [source table](../amembrane/sources.csv) lists the URLs and SHA-256 hashes of the MaxQuant parameters and the reviewed human FASTA file. It contains 20,414 entries. A change in the reference file will stop the script.
- The [project file list](https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD027456/files?pageSize=100) supplied the sizes, locations and RAW file checksums. We read the last 65,536 bytes of [txt.zip](https://ftp.pride.ebi.ac.uk/pride/data/archive/2022/05/PXD027456/txt.zip) for its directory. We read a short prefix of the local header at byte 5,742,490,795. We then read the 343,590,950 compressed bytes of txt/msmsScans.txt in nine ranges. We verified the ZIP size and CRC32 after decompression. [source.csv](source.csv) gives the SHA-256 hash of that table.
- The scan table has 71 labels. One ends with a duplicate suffix. Its 50,741 rows have the same ordered scan numbers, charges, assignments, peptide sequences and modification annotations as its original. These fields have the same digest. All candidate masses agreed within one part per million between the copies. We used the original label once. No participant identifiers are in the results.
- We excluded 229,560 scans with zero charge or no finite mass. For the remainder, we checked the reported neutral mass against the charge and the measured mass-to-charge ratio. The difference was less than 0.0001 Da. All usable spectra show HCD fragmentation and FTMS measurement. We read direct assignments in the scan table. A peptide name transferred from another run cannot supply a missing fragment spectrum in this test.

## Mass test

The study used MaxQuant 1.6.5.0 and Trypsin/P. This enzyme setting allows a cut after K or R even before P. The search permits two missed cuts. It uses peptides of at least seven residues and mass at most 4,600 Da. Each C has a carbamidomethyl group. The test allows oxidation of M and acetylation of the protein start. These changes add 57.021464, 15.994915 and 42.010565 Da respectively.

The 42 amino acids of A are `MQSLISPVTKAILVALFIFAILLILYVILWYICRDVDCDHGI`. Trypsin/P gives three pieces. We tested these pieces and the two products with one missed cut. The uncut molecule exceeds 4,600 Da with these modifications. [forms.csv](forms.csv) gives 11 A forms and 25 control forms. The controls are fully cleaved, 7–24 residues long and free of M. Each control sequence matches only one reviewed human protein after treating I and L as equivalent. We selected UQCR11, TOMM7, GAPDH and LDHA for recovery in the earlier results. They cannot give an unbiased detection rate.

We used five parts per million (ppm) as the main absolute mass error limit. The error is one million times the measured mass divided by the predicted mass, minus one million. [precursors.csv](precursors.csv) reports scan and form pairs. The study assignment can match the sequence and tested changes (same), fit a different assignment (other) or be absent (unassigned). The same test treats I and L as equivalent. The study search library can exclude a sequence even when the instrument measured it.

| Screen | Mass rule | A matches | Unassigned |
|---|---|---:|---:|
| full | 5 ppm | 642 | 307 |
| study45 | 4.5 ppm, the study main limit | 604 | 271 |
| full20 | 20 ppm, the study first search limit | 2,088 | 985 |
| plus_isotope | 5 ppm around the predicted mass plus 1.003355 Da | 259 | 99 |

The tests can overlap. Do not add their counts. The first three had no match to the middle alone or end alone. The isotope test added one possible middle mass and 23 possible start-and-middle masses. We did not test the spectra from this extra screen. [paired.csv](paired.csv) counts brains in the main comparison. Counts indicate presence in either or both fractions. They do not measure abundance.

## Selection of fragment spectra

We chose F3 because F3 and F4 tied for the most small membrane controls in E085. We chose the F3 and F7 pair with the smallest combined source files for a local check. This choice can favor lower numbers of scans. The [plan](PLAN.md) records the changes in scope.

1. Priority 0 includes all five unassigned start-and-middle matches from the main screen. These have precursor charge 7 and come from F4 or F5.
2. Priority 1 includes all 21 matches for the start within the selected F3 and F7 pair. The study assigned another sequence to 11 of these spectra. Ten had no assignment.
3. Priority 2 uses the first directly assigned UQCR11, GAPDH and LDHA control in each of these two runs if available. F7 has no direct UQCR11 assignment.
4. After the initial check we added priority 3. It includes the other 80 unassigned start matches in F3 and F7 and seven additional direct UQCR11 assignments from F3. This extension covers the same ten brains.

We used the [PRIDE PROXI service](https://www.ebi.ac.uk/pride/proxi/archive/v0.1/spectra) and the public spectrum identifiers derived from scan numbers. Early ProteomeCentral requests returned HTTP 400 or 500. Some PRIDE requests timed out. We used the full PRIDE response, with retries. We required a readable record with the correct spectrum identifier and matching nonempty intensity and mass lists. Results use an index in reproducible sorted order. The temporary files retain the mapping until cleanup. SHA-256 is for the response bytes. Server formatting can change the hash.

The selected ion in a spectrum can differ from the precursor estimated by MaxQuant. The flag agrees requires the same charge and a difference of at most 0.025 mass-to-charge units after allowing up to two isotope spacings in either direction. This is a separate quality check. It does not change the 5 ppm rule. We retained all spectra and counted agreement separately.

## Fragment scores

We reused the design of the [E042 screen](../../experiments/E042.md). The main test uses the 50 highest intensity peaks. The test considers the b and y fragments on each side of each possible cut. We allowed fragment charges 1 and 2 below the precursor charge and error up to 20 ppm. We matched each measured peak at most once. A site counts once even if both sides matched. The secondary test uses 100 peaks and charges up to 6 below the precursor charge.

The minimum evidence is five sites, at least 60% of all sites and at least 15% of the retained intensity. The score is the fraction of sites plus the fraction of intensity. The alternative column gives the best scoring candidate among the reviewed human sequences within 5 ppm of the measured mass. The candidates allow up to two missed cuts, removal of the first M, acetylation at the protein start, up to two oxidized M residues and no isotope shift or one positive shift. A lower-case m means oxidized M. This list excludes many possible modifications, splice forms and noncanonical peptides. Competing matches are candidates. We did not calculate a study-wide false discovery rate. Only an A spectrum that passes the test triggers comparison to 499 rearrangements with the same last residue.

## Local files and integrity

We verified the first 1 MiB of each selected file was available before transfer. We then requested the rest in ranges of at most 64,000,000 bytes. The two files require 4.58 GB together. Timeouts, closed connections and connection failures interrupted several transfers. Some 2 MB retries also failed. We reassembled incomplete ranges from smaller requests and compared local bytes with separate transfers. The script for a new download reads ranges again when incomplete. It checks the complete SHA-1 against PRIDE. A failed checksum excludes the file.

- [integrity.csv](integrity.csv) records file sizes and full digests. [chunks.csv](chunks.csv) records SHA-256 by range. [probes.csv](probes.csv) reports 39 F3 boundary tests and 16 tests of 8 MB each. The two larger areas start at bytes 1,217,048,576 and 2,241,048,576. Indices start at zero. The end in the table is exclusive. All 55 checks agreed. These tests cover only part of the file. The full F3 checksum still failed. We excluded the local F3 file from scoring. The cause can be in the local copy or the archive. We cannot distinguish them.
- [pair_files.csv](pair_files.csv) lists the one file used for direct scoring. The name refers to the planned pair. We read the selected F7 scans with the query command in [ThermoRawFileParser](../areader/METHODS.md). We used the same nine scan numbers, target forms and scoring rules as the online check. This is a technical comparison with the same observations. The hash in [pair_sources.csv](pair_sources.csv) covers the JSON serialization of the selected ion, charge and list of peak pairs. Local peak counts differed from the PRIDE responses in nine scans. The number of cut positions and the pass decisions agreed in both tests. A different peak list can change an intensity score.
- The 118 online spectra come directly from PRIDE. Their presence does not validate a downloaded RAW file. The local file tests do not validate the remaining online spectra.

## Other data sources

We searched the first 100 PRIDE results per [term](queries.csv). The eight terms returned 172 records and 168 distinct projects on the search date. Of these, 36 titles or descriptions contained neuron, neural, neuroblastoma, iPSC or brain. We reviewed seven projects in detail. This limited review can miss other studies.

- [PXD063188](https://www.ebi.ac.uk/pride/archive/projects/PXD063188) separates nucleus and cytoplasm. [PXD063724](https://www.ebi.ac.uk/pride/archive/projects/PXD063724) focuses on nuclei. [PXD045861](https://www.ebi.ac.uk/pride/archive/projects/PXD045861) and [PXD040310](https://www.ebi.ac.uk/pride/archive/projects/PXD040310) use proximity labelling.
- [PXD014284](https://www.ebi.ac.uk/pride/archive/projects/PXD014284) and [PXD014350](https://www.ebi.ac.uk/pride/archive/projects/PXD014350) concern cortex after death. We could not verify the required developing neuron pairs.
- In [PXD022378](https://www.ebi.ac.uk/pride/archive/projects/PXD022378), the mouse sample map lists 22 rows. It pools treatments in its two membrane channels. The separate [mouse neuron maps](https://pmc.ncbi.nlm.nih.gov/articles/PMC5775508/) give six pellets for maps 1–5 and cytosol for maps 2–5. We checked the labels in the supplemental protein table. We did not test mouse peptide spectra.

## Reproduction

Use Python 3.11 or later, curl and an empty temporary directory outside the repository. Start in this directory. The archive and reference sources can change. Save the previous outputs before a new run. Check [the source hashes](../amembrane/sources.csv).

```sh
w=$(mktemp -d)
python3 fetch.py "$w"
python3 scan.py "$w"
python3 competition.py "$w"
python3 actin.py "$w"
python3 proxi.py "$w" 3
python3 score.py "$w"
python3 leads.py "$w"
```

If the online service times out, repeat proxi.py and score.py. The first command skips responses already present. Check the access column before reporting counts. The actin test compares the mass of the oxidized, acetylated start of A with the mass of unmodified EITALAPSTMK. It checks the sequence in the same reviewed human FASTA reference. Different proteins can share that sequence.

The following commands are optional for the separate local comparison. Allow room for the two large files. A failed transfer needs a retry. A checksum error after a complete transfer requires exclusion and review. Run audit.py only when both files are complete. It requests additional bytes to test file integrity.

```sh
python3 pair.py "$w"
python3 audit.py "$w"
```

We used only F7 after checking its SHA-1. Set DOTNET and PARSER to the paths of the runtime and parser library from [the reader instructions](../areader/METHODS.md). The final command uses only the saved tables. It does not recalculate scores from the underlying data.

```sh
python3 rawcheck.py "$w" "$DOTNET" "$PARSER" 7
python3 check.py
```

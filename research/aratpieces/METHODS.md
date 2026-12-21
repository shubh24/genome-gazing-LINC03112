# E119 · Rat peptide searches

20 December 2026 · [Plan](PLAN.md) · [Report](README.md)

## Reproduce

Use Python 3.11 or later and curl. Run from this folder with the rest of the repository available. We used Python 3.13.5. The offline test reads the retained tables. It needs no downloads.

```sh
python3 -B check.py
```

The following optional commands replace result files. Run them in a separate checkout. Use an empty folder outside the repository for temporary data. Allow at least 1 GB of temporary space. The availability tests can time out and can give different results later.

```sh
work=$(mktemp -d)
python3 -B collect.py "$work"
python3 -B survey.py "$work"
python3 -B spectra.py "$work"
python3 -B compare.py "$work"
python3 -B alternatives.py "$work"
python3 -B slice.py "$work"
python3 -B mapping.py "$work"
python3 -B availability.py "$work"
python3 -B retry.py "$work"
python3 -B probe.py "$work"
python3 -B check.py
```

## Data and sequence checks

We used the [PRIDE study search](https://www.ebi.ac.uk/pride/ws/archive/v2/search/projects?keyword=rat%20hippocampus&pageSize=100) and checked the available file types. We selected two studies with accessible MaxQuant tables and rat hippocampal material. This is a limited sample. We did not find protein data specifically linked to the [Biever or Glock runs](../pause/report.md). E072 examined reading in rat neuron cultures and adult hippocampal material. Here we use another culture experiment and a study of young rats. Different ages, treatments and sample selection limit comparisons.

- [Neuron study](https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD088924/files?pageSize=100&page=0), MaxQuant 2.6.3.0. All four antibody preparations in combined.zip. We kept both types of antibody and both calcium conditions. An antibody pull-down captures material associated with a chosen target. The input does not represent all proteins in a cell. PRG1 selection cannot tell us whether A associates with another membrane protein.
- [Slice study](https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD040890/files?pageSize=100&page=0), MaxQuant 2.0.3.0. Each of the MP and NM tables has 16 runs. The [study report](https://pmc.ncbi.nlm.nih.gov/articles/PMC10135248/) describes pooled slices and metabolic stress treatments. We checked all rows regardless of condition.
- Download the ZIP directory and requested members in byte ranges. Verify decompressed sizes and CRC32 values. Check the two supplied SHA-1 values for the slice reference and sample list. The neuron settings had a size but no supplied SHA-1. [File checks](sources.csv) give source URLs and local SHA-256 values. The archived scan tables contain initial masses. Detailed peaks for neuron scans come from PRIDE PROXI.
- Obtain [rn7 chromosome 20](https://api.genome.ucsc.edu/getData/sequence?genome=rn7;chrom=chr20;start=54419500;end=54427000). Check the uppercase interval and local context with the [E067 hashes](../animalstarts/intervals.csv). Translate the plus strand from 54,423,437 to 54,423,565 inclusive. Check all 42 amino acids and the stop. Use the rat reference UP000002494 supplied in PXD040890, dated 17 June 2021. We used this reference as a comparison for both studies. We cannot confirm the exact search library for the neuron study.
- Check each prediction against [all reference proteins](library.csv) and [reported peptide sequences](reported.csv). Exclude reversed entries and possible contaminants in the peptide tables. Positive MS/MS Count marks a row with fragment evidence. Compare exact matches and sequences with leucine and isoleucine treated as equal. Also look for reported pieces of at least seven residues inside the predicted pieces. A sequence can occur in more than one protein.

## Mass and sequence tests

1. Use the masses in the [E102 calculation](../afractions/scan.py). Model trypsin cleavage after K or R, including before proline. Include both adjacent pairs of pieces. Apply the reported fixed cysteine change of 57.021464 Da. For pieces starting with methionine, include oxidation, acetylation at the start or both. One dalton (Da) is a unit of mass.
2. Keep finite positive neutral masses and charge 2 through 8. Match within five parts per million of a predicted mass. Use the MaxQuant Identified flag and a nonempty sequence to define an accepted assignment. Keep Reverse rows separate. MaxQuant can list a suggested sequence even without an accepted assignment. The [neuron table](runs.csv) and [slice tables](slice_runs.csv) have different row units. We did not add their counts.
3. Use all 39 candidate neuron scans. Select a control with the largest total ion current per run and protein, if available. Require an accepted sequence of at least seven amino acids, no variable change, and the same sequence in the comparison protein. Allow leucine and isoleucine to match. This procedure favours strong signals and permits shared fragments. Compare [the reported control assignments](controls.csv) and [control scan counts](slice_controls.csv). They do not calibrate the sensitivity to a water-repelling chain of length 42.
4. Request the [54 selected neuron spectra](selection.csv) from PRIDE PROXI. Match the public identifier and verify the fragment lists and the MS level. Require agreement on charge and a mass-to-charge difference of at most 0.025 after correction of up to two isotope steps. All passed. The recorded times differed by less than 0.031 second. [Spectrum hashes](spectra.csv) retain a SHA-256 value for each response. Server formatting can change the bytes.
5. Use the [E102 score](../afractions/score.py) on the strongest 50 peaks. Count predicted fragments from either end of the sequence within 20 parts per million. Allow fragment charges below the original charge up to two. Sum the fraction of possible cuts and the fraction of peak intensity that matched. Mark a pass if the matched intensity reached 15 percent and matched cuts reached both five and 60 percent. Report evidence from both ends separately. Repeat with the strongest 100 peaks and fragment charges up to six. Check the original selected mass separately within ten parts per million for these same spectra. The original mass check does not extend the selection to new spectra outside the five parts per million table screen.
6. Compare each possible A spectrum with the sequence that MaxQuant suggested. See [direct scores](scores.csv), [alternatives](alternatives.csv) and [summary counts](summary.csv). We did not infer an overall rate of false identifications. The comparison does not exclude mixed spectra. Test the earlier actin conflict using the unmodified ACTB fragment from the rat reference. We found the peptide sequence in rat ACTB and checked its predicted mass. The result does not address physical binding.

## Why the 158 slice masses remain unresolved

The PRIDE file inventory lists 32 Bruker instrument archives with a combined size of 109,876,136,411 bytes. It lists two result ZIPs, a sample list and a reference file. No separate MGF or mzML file of individual spectra appears there. We checked both MaxQuant archives. The accumulatedMsmsScans tables give combined precursor masses but lack lists of individual fragment peaks. The separate PASEF table maps instrument frames to precursors. Here PASEF refers to a method that separates ions by mobility before measuring fragments. A precursor is the selected ion before fragmentation.

The [mapping check](mapping.csv) gives the number of precursor identifiers for each unassigned combined scan. In 100 cases the table lists one identifier. In the other 58 cases the table lists two through six. The combined scan number never equals any of the corresponding precursor identifiers. It cannot simply replace an instrument scan number.

- We tested [archive availability](availability.csv) at index zero in the first file of each set. Both name formats timed out. A curl exit code of 28 and HTTP code 000 indicate that no response arrived in time.
- In the [retry](retry.csv), we used the first unassigned mass match with a single precursor identifier in each set. We tested the combined number as an index and the precursor identifier as a scan number. We tried names with and without the .d suffix. The neuron control worked. Two queries for one slice record returned a different spectrum. The others timed out.
- The [index check](probe.csv) uses the combined number, the precursor identifier and that identifier minus one as possible indexes. For example, the NM candidate had an expected mass-to-charge ratio of 571.319 and an estimated time of 2,528 seconds. The record at index 5,733 gave 658.736 and 100 seconds. It cannot identify the candidate. Any identification would require a verified correspondence, including the correct precursor and timing.

The probes measured access only. We did not assign the returned spectrum to A. Neither a timeout nor a different spectrum justifies an absence claim. Access to a verified mapping and to the actual fragment peaks would permit further checks of the 158 cases.

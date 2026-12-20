# Search method

## Measurements

[PRIDE PXD069736](https://www.ebi.ac.uk/pride/archive/projects/PXD069736) provides processed mzXML spectra from [human neuronal differentiation](https://pmc.ncbi.nlm.nih.gov/articles/PMC13534637/). The study pooled labeled samples from three time points before fractionation. A fraction is not a separate person, neuron or time point. This search uses MS2 fragmentation. It does not use reporter ions to measure amounts at different stages.

The source list is files.json. The original streams were slow. We retained the first candidate scans and used the mzXML index to resume. Ten files started with an uninterrupted sequential read from byte zero. Two files used indexed reads throughout. The first indexed block in each resumed file repeats 1,000 scans. All candidate scan records in the overlap must agree. The script checks exact byte counts, scan numbers and block sizes for the indexed segments. Each .ranges file gives the prefix cutoff, final scan number and SHA-256 values for indexed blocks. PRIDE gave no checksum in the metadata. We did not check a whole-file hash. Only the indexed blocks have exact MS2 scan totals. The reported total scan count includes MS1, MS2 and MS3.

To repeat with fresh files, put stream.py, ranges.py, score.py, compete.py, nulltest.py and files.json in a clean folder next to the peptide folder. Use Python 3. Run these commands in order.

    python3 ranges.py
    python3 score.py
    python3 compete.py
    python3 nulltest.py

Without a saved prefix, ranges.py reads each file from scan 1. The final three commands can also use the saved .jsonl files directly. The initial stream and retry logs describe failed transfers. Only the completed indexed results enter the final report.

## Initial screen

- Targets were the predicted human A and B fragments after trypsin cleavage, with a minimum of seven amino acids. The screen also included oxidized methionine. Controls were human actin, GAPDH and ATP synthase subunits e, f and g. Control fragments had 8 to 24 amino acids. See stream.py for exact settings.
- The search used the deposited precursor charge. It required a precursor mass error of at most 50 parts per million after 0, 1 or 2 isotope corrections. It accounted for fixed TMT labels on peptide starts and lysines, and fixed carbamidomethylation on cysteine.
- For each spectrum the score combines two proportions. The first is the proportion of peptide bonds supported by matching b or y ions. The second is the proportion of intensity assigned among the 50 strongest peaks. Each peak can count once. Fragment tolerance was 0.5 daltons. Product charges were one and, for precursor charges of at least three, two.
- The first filter required at least five supported bonds, at least 60% of possible bonds and at least 15% of the selected peak intensity. For each retained match, the program compared the score with up to 499 distinct shuffled sequences with the same final residue. It retained a tail fraction of at most 0.01 after adding one to numerator and denominator. The two repetitive seven-letter B fragments have only 59 distinct alternative shuffles. They cannot pass this last filter. This check is a ranking screen. It does not estimate a study-wide false discovery rate.
- The comparison in competition.csv uses the same scoring method on alternative peptides from the reviewed human UniProt reference, including isoforms. It allows up to two missed cuts and one oxidized methionine. A higher competing score indicates ambiguity. It cannot identify the alternative protein with certainty.
- The additional check in screen_null.csv uses uncorrected monoisotopic precursor masses within 10 parts per million. It compares each fragment's best score across all eligible spectra with the best scores for shuffled sequences. The comparison is exploratory. It does not replace a full proteome search.

## Limits

The screen does not include every modification, alternative start, incomplete digestion product or unreviewed competitor. The main A fragment is highly hydrophobic. The short terminal fragments can be difficult to recover. Strong signals for abundant known proteins do not establish sensitivity for a rare 42-amino-acid product. A negative result cannot establish absence of translation.

Use Python 3.11 or later. From the peptide directory, run `python3 restore.py --reference-only` first. Keep findings.txt there. For a new indexed download, all scan counts come from the indexed blocks. The original prefix cutoffs apply only to the first run. Source files and candidate spectra can be large. To verify the coverage after the search, run `python3 audit.py`.

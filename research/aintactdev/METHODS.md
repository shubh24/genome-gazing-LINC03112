# Methods for the human neuron peptide search

20 December 2026. See [the study](https://doi.org/10.1016/j.molmet.2018.08.006), [PRIDE PXD008795](https://www.ebi.ac.uk/pride/archive/projects/PXD008795), [the plan](PLAN.md) and [results](README.md).

## Source and scope

The study measured human peptides with no deliberate protein digestion. [Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC6197775/#tbl2) links the CORTEX culture to WA09 cortical neurons and the POMC culture to HUES9 hypothalamic neurons. The authors describe experiments in hypothalamic cultures 25 to 90 days after differentiation. We did not assign a precise age to any file. These are cell extracts. We did not measure peptide release outside the cell.

We first considered [PXD033816](https://pmc.ncbi.nlm.nih.gov/articles/PMC11189816/), which measured material secreted by cells generated directly from fibroblasts. We chose the stem cell extracts in PXD008795 because they fit the question about A in developing neurons. We did not analyze PXD033816. The earlier E091 top-down spectrum screen used MSV000093728. None of those spectra enter this comparison.

## Reproduction

Use Python 3.11 or later with the standard library and curl. From this directory use a new temporary directory outside Git. The neuron files need about 200 MB.

```sh
set -e
w=$(mktemp -d)
python3 fetch.py "$w" --include-adult-tables
python3 analyze.py "$w" --include-adult-tables
python3 check.py
```

The flag includes the separate adult assignment tables in the saved results. The last command alone checks the saved counts and tests synthetic inputs without downloading study files. [fetch.py](fetch.py) uses the [PRIDE file list](https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD008795/files?pageSize=200). We retrieved the authors' MGF peak files and compressed mzIdentML identification files. Each [input](inputs.csv) has a PRIDE SHA-1 and our SHA-256. Both refer to the downloaded bytes. The PRIDE size for each compressed assignment file refers to the uncompressed XML. The study is public. Keep temporary raw data outside Git.

## How we counted

1. [analyze.py](analyze.py) maps the MGF filenames from each mzIdentML file. Use the zero-based spectrum index in each file and check every reported charge and experimental mass-to-charge ratio against the corresponding peak file. Accept rank-one assignments that the original software marked as passing. Use at most one reference sequence per control spectrum. Count the distinct chains separately. Do not merge repeated spectra into a count of people.
2. For A use the same human prediction as [E090](../aintact/review.py). Compare full chains and any shared eight-amino-acid sequence after treating leucine and isoleucine as equivalent. Apply the [E004 scale](../location/README.md) to every sequence with at least 19 residues. No claim of membrane location follows from this score.
3. The paper describes a fixed addition to cysteine called carbamidomethylation (CAM). The cortical search settings and recorded chains include it. The deposited hypothalamic search omits it. Check both assumptions, as stated in the plan. Add 57.021465 daltons per cysteine in CAM forms. Also test the first methionine with one extra oxygen, the N-terminus with an acetyl group and both changes. This gives eight predictions. In [targets.csv](targets.csv), a value of 1 for study_setting means agreement on the cysteine setting. It does not imply that the study observed the chemical form.
4. To calculate neutral mass, subtract the proton mass of 1.007276467 daltons from the reported mass-to-charge ratio and multiply by charge. Use a tolerance of ten parts per million for this mass and 0.05 for fragment mass-to-charge values, following the published search. We did not add isotope error corrections or adjust the reported charges. Every spectrum enters the initial search. No prior identification is required.
5. At each possible cut, calculate masses of the N-terminal b fragment and C-terminal y fragment. Include water in y masses. Use charges 1 and 2 up to the measured charge. Match peaks by the smallest absolute mass difference. Use each peak once. Give one vote per cut regardless of direction or charge. Require six distinct cuts, two or more distinct cuts on each side, and at least one cut within ten positions of each end. This uses E091's cut rule on charged peaks. An instrument can fail to observe an intact peptide or miss individual fragments.
6. For each candidate, keep both ends and shuffle the internal amino acids 999 times using seed 103017. Count orders that equal or exceed the observed number of cuts. Keep modifications attached to the corresponding residues. Recalculate fragment scores for any published competing assignments. Compare assigned beta endorphin and all 35–49 residue and exactly 42-residue single assignments against their own chains, including the modifications specified in the identification records. The length groups overlap.
7. After the initial neuron screen, repeat fragment matching at 0.01 for A and the controls of length 42. Compare each control spectrum to 99 random internal orders of its modified residues. Reuse each order across the two tolerances. This is a check of the scoring rule. It does not give an error rate for the full search. The controls are conditional on a prior match, so their recovery cannot measure absolute sensitivity. We did not compare all proteins with every unassigned spectrum or claim a positive identification.

## Adult comparison

We attempted to retrieve all eight supplementary adult peak files. Transfers repeatedly ended before completion. To avoid selecting individual runs we excluded all adult peaks. The five complete mzIdentML tables passed checksums. We limited the adult comparison to a separate search of the rank-one passing assignments in these tables. Count a spectrum once even when it has several assignments. Count sequences without modification annotations. Check the full sequence and runs of eight amino acids with I and L treated as equivalent. This follow-up cannot test unassigned adult spectra.

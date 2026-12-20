# LINC03112 in human neural development

Both precursor samples had more RNA matches per 100 million reads than the embryonic stem cells. The precursor samples did not show a consistent increase in ribosome footprints per RNA match relative to day 14 neurons.

## Data and method

The six RNA files from [GSE100007](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE100007) passed the NCBI size and MD5 checks. The scan included 2,076,865,812 RNA reads. The table pairs each RNA sample with the ribosome sample for the same stage and replicate number. See [pairs.csv](pairs.csv) for run IDs and counts.

A match required at least 21 consecutive letters in the expected direction within the 129-base region on GRCh38 chrX, bases 2584026 to 2584154, minus strand. Each rate uses 100 million total reads from its own file. The ratio is the footprint rate divided by the RNA rate. The last column counts each different full read sequence once per file before the calculation. This check cannot identify individual molecules.

| Stage | Set | RNA rate | Footprint rate | Ratio | Ratio with repeated sequences counted once |
|---|---:|---:|---:|---:|---:|
| Embryonic stem cell | 1 | 1.62 | 2.28 | 1.41 | 0.57 |
| Embryonic stem cell | 2 | 2.92 | 6.98 | 2.39 | 0.70 |
| Neural precursor | 1 | 9.61 | 46.57 | 4.85 | 2.54 |
| Neural precursor | 2 | 11.03 | 18.88 | 1.71 | 0.99 |
| Day 14 neuron | 1 | 17.03 | 28.38 | 1.67 | 0.38 |
| Day 14 neuron | 2 | 9.67 | 30.96 | 3.20 | 1.01 |

A stricter 30-letter match also gave higher RNA rates in both neural stages than in stem cells. The stem cell files had only two and three RNA matches at the 21-letter threshold.

## Limits

The 51-letter RNA reads cannot show all 129 letters on one molecule. Four reads crossed the candidate splice junction at 2583843. Three came from precursor set 2 and one came from neuron set 1. Each matched at least 12 letters on each side. These reads do not extend to the 129-base region. They give too little information to compare full RNA versions.

The scan did not check every match for a unique position in the genome. The fraction of usable reads can differ between files. A high footprint rate can result from more ribosomes starting or from ribosomes staying longer. This comparison cannot measure completed peptides or identify a pause at codon 35.

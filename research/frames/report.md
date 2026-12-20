# Can the human data show a change from reading frame B to A?

No reliable comparison is possible. Of 135 different matching read sequences, only five passed the main check. All five came from one sample.

## Results

The table shows counts of different read sequences. Columns with three values give the counts for A, B and the third frame, in that order.

| Sample | Control reads examined | Target sequences | Main check at 60% | Additional check at 50% |
|---|---:|---:|---:|---:|
| Stem 1 SRR5680913 | 452,542 | 2 | 0 / 0 / 0 | 1 / 0 / 0 |
| Stem 2 SRR5680914 | 2,146,110 | 5 | 0 / 0 / 0 | 0 / 0 / 0 |
| Precursor 1 SRR5680917 | 2,082,165 | 32 | 0 / 0 / 0 | 3 / 2 / 1 |
| Precursor 2 SRR5680918 | 625,507 | 31 | 3 / 1 / 1 | 9 / 2 / 2 |
| Neuron 1 SRR5680921 | 3,000,000 | 21 | 0 / 0 / 0 | 1 / 0 / 0 |
| Neuron 2 SRR5680922 | 509,404 | 44 | 0 / 0 / 0 | 2 / 0 / 2 |

A zero means that no sequence met the test. The second precursor sample gives 1 / 1 / 0 at 65% and 0 / 0 / 0 at 70%. The evidence is too weak to establish that the cells prefer A.

## Checks

- I checked the human sequence in GRCh38 on the RNA strand. With the first letter of A at 0, the proposed B starts at −106 and its stop starts at +113. Its reading frame is +2. The A stop starts at +126. A possible start in DNA does not establish that the RNA includes it.
- I used the six complete target scans from [GSE100007](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE100007). Each different full read with an exact 21-letter match anywhere inside A counted once. I required letters 4–24 to match the region shared by A and B. I also required a visible sample tag and four adapter letters. These checks retained 95 sequences.
- I grouped reads by tag position as an estimate of fragment length. I used 1,390 known coding genes on human chromosome 19 as controls. I kept exact matches of letters 4–24 unique within the selected coding regions. The control reads came from the beginning of each run. Several transfers ended early. The first neuron sample uses the previous control table. The second neuron sample uses counts saved before a transfer retry.
- For each sample and length, the earlier calibration rule required at least 100 distinct control sequences and at least 60% in one frame. I subtracted the most common control phase from the target phase, modulo three. A phase difference of zero fits A. Two fits B. The rule estimates frame preference in a group. It cannot establish the true frame for an individual read.
- Controls with low phase agreement, short targets and unequal sample coverage limit this comparison. These counts cannot establish completed peptide production or a pause at a specific codon.

## Reproduction

Run `python3 recount.py` here to check thresholds from the saved tables. It requires no downloads. The output gives the threshold, run, A count, B count and third frame count. The full script `analyze.py` uses the local candidate files, GRCh38 reference data, ENA FASTQ prefixes and saved controls. The prefixes are incomplete gzip files by design. The script counts complete records only. The download helper requests up to 48 MB per sample. If a request fails, the resulting prefix length can vary.

[Original conjecture](https://conjectures.claude.com/genome-gazing/25)

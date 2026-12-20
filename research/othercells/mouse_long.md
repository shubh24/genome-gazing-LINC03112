# Mouse RNA molecules that link the recipe and two expected joins

Across 5 pooled samples and 12,388,039 long reads, 9 reads support the recipe region and both joins. Of these, 6 align across all 129 reference positions. These reads support the structure of the RNA. A sequence alignment can include errors and gaps. It cannot show an exact intact recipe on every molecule or prove translation.

| Stage | Run | Reads | Recipe region | Recipe and both joins | All 129 positions and both joins |
|---|---|---:|---:|---:|---:|
| E15.5 | SRR14630760 | 2,324,306 | 1 | 0 | 0 |
| E17.5 | SRR14630759 | 2,800,319 | 2 | 2 | 1 |
| P1.5 | SRR14630758 | 2,162,986 | 1 | 1 | 1 |
| P8 | SRR14630757 | 2,711,619 | 0 | 0 | 0 |
| Adult | SRR14630756 | 2,388,809 | 9 | 6 | 4 |

## Read checks

| Run | Record | Reference positions covered | Identity over recipe alignment | Identity over combined alignment |
|---|---:|---|---:|---:|
| SRR14630756 | 210946 | 1 to 129 | 94.0% | 95.6% |
| SRR14630756 | 230465 | 5 to 129 | 97.6% | 96.8% |
| SRR14630756 | 334235 | 1 to 129 | 97.7% | 92.4% |
| SRR14630756 | 1373605 | 9 to 129 | 98.4% | 94.8% |
| SRR14630756 | 1388104 | 1 to 129 | 93.9% | 93.5% |
| SRR14630756 | 1775494 | 1 to 129 | 96.9% | 92.1% |
| SRR14630758 | 394368 | 1 to 129 | 96.2% | 95.2% |
| SRR14630759 | 1312168 | 3 to 129 | 92.4% | 94.2% |
| SRR14630759 | 1998341 | 1 to 129 | 94.1% | 95.1% |

## Data and method

The [study](https://www.nature.com/articles/s41597-022-01165-0) pooled cDNA from mouse neural stem cells for each stage. We searched [SRP321063](https://www.ebi.ac.uk/ena/browser/view/SRP321063) directly. Each run contains amplified cDNA. Two reads can come from the same RNA molecule. A reverse alignment can reflect the sequenced DNA strand. Counts are too small to compare stage abundance. A zero means that no read passed these filters.

We verified SRA archive size and MD5 against NCBI. Read and base totals agreed with ENA. Each record number is a one-based row in vdb-dump READ output. The sequence comes from the [mouse chromosome 7 assembly](https://www.ncbi.nlm.nih.gov/nuccore/OZ077248.1?from=492541&to=493890). We compared both directions. The first screen required one exact 13-letter match to the recipe or 12 matching 13-letter windows in the 8,000-letter region. A second screen used a 10-letter seed every four positions and local alignment with 2 points per match and a penalty of 3 per mismatch or gap letter. An error can prevent a seed match.

The recipe and downstream control require at least 100 of 129 reference positions at 85% identity or higher. Each candidate join requires at least 30 positions on each side at 85% identity across the alignment. We tested the join after 492712 to 493313 or 493317 and the join after 493435 to 493619. The first two options count as one event. For linkage we also require one continuous spliced alignment starting within the first 11 reference positions and extending through at least 370 positions, at least 85% identity, and a higher score than the genomic sequence. We checked a similar region on chromosome 15. The tests do not check the full genome for other alignments. The thresholds are exploratory.

## Files

Use the retained candidate files to repeat the checks. Compile long.c with cc -O3 long.c -o long and longalign.c with cc -O3 -dynamiclib longalign.c -o longalign.dylib on macOS. Run python3 align.py followed by the run IDs as arguments. Run python3 longreport.py. The control test checks both directions, both expected joins, the unspliced sequence, the chromosome 15 region and a negative control. The files linked.csv and anchors.csv give record-level evidence, including exact matching stretches in each region. These stretches are from the same reads.

## Additional checks

0 of the 9 strict reads contain a perfect match to all 129 letters. The best score favored the acceptor at 493317 in 9 strict reads. The candidate acceptors differ by only four letters. Sequencing errors can affect this comparison. The first join has at least ten exact letters on each side in 3 strict reads. For the second join the count is 2. See crosscheck.csv for all candidate reads before the continuous alignment filter.

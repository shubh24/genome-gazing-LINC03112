# Is there a pause at codon 35?

A local peak is possible. The exact position is uncertain. The later part of the largest file does not show a maximum at 35 under any of the three estimated offsets.

[Anthropic](https://conjectures.claude.com/genome-gazing/25) attributes 86 of 217 footprints at one position to Glock et al. [6], untreated rat neuron cultures ([SRP264878](https://www.ebi.ac.uk/ena/browser/view/SRP264878)). The larger files here are adult hippocampal monosomes from Biever et al. [9] ([SRP211959](https://www.ebi.ac.uk/ena/browser/view/SRP211959)). Anthropic also used this study. The studies differ in sample preparation.

## Estimates from known genes

These results use incomplete file prefixes. Each row is a run. We cannot establish that the runs use independent animals. The P site holds the growing chain. The A site receives the next amino acid. They differ by one codon.

| Run | All matches | Assigned P sites | At 35 | Highest count in codons 27–41 |
|---|---:|---:|---:|---|
| Biever SRR9596299 | 73 | 46 | 11 | 11 at 35 |
| Biever SRR9596297 | 14 | 12 | 1 | 5 at 36 |
| Glock SRR11853162 | 4 | 3 | 0 | 1 each at 28 and 36 |
| Glock SRR11853163 | 0 | 0 | 0 | None |

After identical reads count once, the two Biever peaks stay at 35 and 36. They contain 10 of 40 and 4 of 9 assigned reads. The A-site peaks occur at 36 and 37. The public summary alone cannot ensure that the position label matches this analysis. The other available prefixes contain only one candidate each in human and macaque. Human neural samples need separate calibration.

## Complete run check

The [complete run](../../fullrat/matches.csv) includes the prefix. Its table lacks the tag positions needed for individual calibration. The controls suggest offsets of 14, 15 and 16 letters. The strongest start peak in the two largest control groups is at 15. We tested each fixed value on the 124 reads. At offsets 14, 15 and 16 the highest counts occur at codons 35, 30 and 31. At offset 15 the full run has 13 at 35 and 17 at 30. The final 51 reads after the prefix give 4, 3 and 3 at codon 35. Their maxima occur at 36, 30 and 37 respectively. See [tail.csv](tail.csv). The two parts of the same run are not independent experiments. Fragment cutting, recovery and repeated reads can also cause local peaks.

Other Biever samples include SRR9596298 for hippocampal monosomes and SRR9596285, SRR9596286 and SRR9596320 for hippocampal polysomes. For a direct comparison, first use the complete untreated Glock runs with the original position convention.

## Methods

Run python3 measure.py and python3 tail.py. The analysis groups reads by the position of the ATCGTA tag. It uses up to 15,000 control matches per run and counts identical controls once. The most frequent distance to a known start codon estimates the P site. Each group needs at least 150 start observations, a peak at least 1.4 times the next count and an offset of 11 to 20. These exploratory filters do not validate each individual position. A peak can reflect the start of translation or an adjacent codon.

To repeat the scan, use the [rat gene table](https://hgdownload.soe.ucsc.edu/goldenPath/rn7/database/ncbiRefSeq.txt.gz) as rat.tsv.gz and bytes 0 to 119999999 of the [rat reference](https://hgdownload.soe.ucsc.edu/goldenPath/rn7/bigZips/rn7.2bit) as rn7head.2bit. Run python3 ctrl.py. It uses complete RefSeq coding transcripts on chromosomes 1 and 10. Compile with cc -O3 scan.c -lz -o scan. Pass each rat FASTQ prefix in [runs.csv](../../rawcheck/runs.csv) to ./scan on standard input and save output as RUN.control. Read letters 7 to 27 must match one control window uniquely. This is not genome-wide mapping. Run python3 extract.py to recover target matches from /tmp/linc-RUN.gz. Each requires 21 consecutive matching letters.

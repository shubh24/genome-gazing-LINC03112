# Methods for the RNA start screen and the MXI1 follow-up

20 December 2026. The [plan](PLAN.md) separates the initial comparison from the tests selected after it. All tests are exploratory. The analyses reuse previously studied samples. The new public MXI1 reduction test has a different cell type.

## Reproduction

Use Python 3.13 and curl. The last two calculations also need pyBigWig 0.3.30 with remote file access. First follow [Human coverage and side analyses](../../docs/REPRODUCE.md#human-coverage-and-side-analyses) through `coverage.py`. Keep local sample metadata in private storage. Start these commands in this directory. For a separate cache, replace `../neural` with the path to the directory that contains `screen.tsv` and `coverage_runs.csv`.

```sh
work=$(mktemp -d)
python3 inputs.py "$work"
python3 paired.py "$work" ../neural
python3 cage.py "$work"
python3 followup.py "$work"
python3 binding.py "$work"
python3 -c 'import pyBigWig as p; assert p.remote'
python3 perturb.py "$work"
python3 recount.py "$work"
python3 check.py
```

The last command checks the saved results offline. All coordinates use GRCh38. Positions in the start tables count from one. Intervals in the code include the initial position and exclude the end, with the first base at zero. Scripts use ENCODE cloud links from the experiment record. Original sources remain outside Git. [File hashes](hashes.csv) give SHA-256 values for reference and RNA inputs. Metadata row order can change.

## Selection and RNA start comparison

1. [inputs.py](inputs.py) uses the three [marked bases](../synthesis/peaks.csv) in E054 and the [individual peaks](../regulators/peaks.csv) in E025. We kept neural cell peaks with an edge at most 500 bases from a marked position or with overlap. In H1 stem cells we required overlap. The [22 qualifying rows](peaks.csv) include cases where one peak lies near two sites. We added RNF2 and KDM2B from the earlier screen. We chose MAP2, DCX, MKI67 and SOX2 as markers of cell state. MAP2 and DCX did not have one direction in all three data sets. The stages are not equivalent.
2. For each gene we used the first transcribed base of the [MANE Select reference transcript](https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5/) from release 1.5. We used the lower coordinate for the positive strand and the higher one for the negative strand. The POLR2A transcript maps to a separate patch in this table. We used the matching NM_000937.5 entry on the primary chromosome in the UCSC ncbiRefSeqCurated track. This single start per gene cannot describe all RNA versions.
3. [cage.py](cage.py) checks the 12 L2 samples of E054 in the [UCSC FANTOM5 tracks](https://genome.ucsc.edu/cgi-bin/hgTrackUi?db=hg38&g=fantom5), reprocessed7. The method called CAGE measures capped RNA ends. We selected each sample by its long label and category. We summed tags per million on the matching strand within 500 bases of the reference position, including the start. We multiplied each interval value by its length inside the window. We checked 100 and 1,000 bases on each side as well. Nearby RNA starts can also contribute. A single gene can have more than one start.
4. Day 12 divided by day 6 gives the change for each repeat label. To retain a direction we required at least 1 tag per million in each of the six samples and the same sign of change in all three repeats. Day 0 and day 18 provide context. [followup.py](followup.py) repeats the calculation for MXI1 in the other three lines after its selection. L2 also appears in this table. [Interval digests](intervals.csv) use concatenated compact JSON coordinate arrays with sorted keys in repeat order. Follow-up hashes use all four days in order for each line.

## Matched groups and controls

- [paired.py](paired.py) links [GSE67528](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE67528) and [GSE106589](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE106589) to the earlier matched neural data. The two public NCBI tables give transcripts per million on GRCh38.p13. We linked runs to sample aliases in the European Nucleotide Archive. We used 42 and 75 runs, respectively. These are the precursor and neuron samples in E014, E015 and E055. They also overlap E029. We kept the earlier corrected labels and exclusions. The first study has 12 paired donors. The second has 18 corrected groups. Clinical groups are combined. We made no clinical comparisons.
- We averaged the gene amounts within group and stage. The ratio is the neuron mean divided by the precursor mean. Zero initial means do not give a ratio. We included signs for all groups. All 15 candidates had positive initial means in both studies. An increase or decrease required at least two thirds of groups in each study. For a candidate to pass the comparison, both studies and L2 had to agree in direction. In the background, we required median RNA of at least one transcript per million in both stages of both studies. We excluded all 19 selected genes. The stricter follow-up required positive baseline values and a variable fold change in both studies. It counted other genes with increases in all 12 donors and at least 15 of 18 groups. The last two columns impose additional positive or equally strong rank correlations with relative coverage. This post-selection count cannot give a probability for a specific regulator.
- For relative coverage we used the change in the ratio of the 129 letters to the shared section from E055. We added base counts before division, across all runs of a group and stage. For the join measure we used the difference between stages in the fraction of reads from the indicated first section among all joins to the same final section. We required at least five joins at each stage as in E015. All groups qualified. Both measurements have limits. Neither proves that the entire recipe is present on any one molecule.
- We used Spearman rank correlations within each study. To check the 15 candidates together, we reassigned group labels 10,000 times. Each draw applies the same permutation of the outcome to all candidates. We used seed 1643351. The adjusted probability uses the largest absolute correlation in each draw. We added one to the number of draws at least as extreme as the observed value and divided by 10,001. We treated each study and outcome separately. This calculation assumes that the labels can be exchanged. It cannot remove differences in cell composition or clinical status.
- After selection, we calculated the partial rank correlation between MXI1 and each outcome. For each marker separately we removed the linear association of each rank with that marker rank. We then calculated the correlation between the two residuals. These results are sensitive to single observations in small groups. MKI67 can reflect the general decline in cell division. A marker can also lie on a causal path. We make no inference about a direct effect from this adjustment.
- We checked the four MXI1 rows in [the earlier atlas calculation](../brake/atlas.csv). These values come from the three stocks and their pooled sample in E011 and E029. They did not determine the initial candidate rule.

## Binding in neural cells

[binding.py](binding.py) reads the [ENCSR934NHU experiment record](https://www.encodeproject.org/experiments/ENCSR934NHU/). The method is chromatin immunoprecipitation with sequencing, or ChIP-seq. It detects DNA associated with the target protein. The two biological repeats came from cells with the same genetic background. There were two technical libraries for the first repeat and one for the second. We verified the MD5 checksum of each original compressed GRCh38 peak file. [binding.csv](binding.csv) gives these hashes and the distances on X and Y.

The primary file ENCFF255WJM is the optimal reproducibility set used in E025. We compared two further processed sets from the same experiment, ENCFF356AAX and ENCFF555EZX. The other two files contain 300,000 intervals each. They include background. These input files can show nearby candidates even at the other start. They cannot establish reproducible peaks by themselves. The nearest summit in the table belongs to the interval with the nearest edge. The shared region on X and Y limits chromosome assignment.

## Reduction of MXI1 in K562 cells

[perturb.py](perturb.py) uses [ENCSR631RKH](https://www.encodeproject.org/experiments/ENCSR631RKH/) (GSE88420) and both listed controls [ENCSR401RKW](https://www.encodeproject.org/experiments/ENCSR401RKW/) (GSE88252) and [ENCSR608CVU](https://www.encodeproject.org/experiments/ENCSR608CVU/) (GSE88396). The two controls used a small RNA with no target. They came from separate experiments. The treated samples were two biological repeats from one cell line. They do not represent independent people. We compared released gene amounts and RNA coverage in ENCODE GRCh38 version V29 only. We verified the gene file hashes. [Source file records](sources.csv) also list ENCODE MD5 values for signal files. We read only the needed intervals from those large files.

Each coverage value in [knockdown.csv](knockdown.csv) is the sum of track signal divided by region length. We report the all-read and unique-read tracks separately. Track values have their own normalization. They cannot serve as raw counts. We sum the X and Y intervals for LINC03112. We include the 129 letters, the shared section and the next 169 letters as in E055. The two first sections are from E011. The other section overlaps RNA on the opposite strand. The MXI1 start column covers the first 100 bases on chromosome 10.

[recount.py](recount.py) matches the same four runs to SRP013565 through the public ENCODE and ENA records. It checks [recount3](https://rna.recount.bio/) raw base depths at the same location. An aligned base counts once for each read that covers it. We required at least 5 × 129 such bases over the recipe in every sample for a comparison. This threshold does not imply five complete molecules. None passed. These are two calculations on the same samples. They do not replicate the neural result.

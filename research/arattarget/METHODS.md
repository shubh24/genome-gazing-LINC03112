# E122 methods and reproduction

Run the commands in this directory. The [plan](PLAN.md) specifies the original tests. The *Nnat* comparison and the checks on distance from a read end followed the first results. All results are exploratory.

## Offline check

Python 3.11 or later needs only its standard library. We used Python 3.13. These checks reconstruct the counts from saved tables and compare the original partial file with E072. Only a full scan can verify the identity and quality of the raw reads.

```sh
python3 check.py
python3 rat_reading.py --check
```

## Repeat the scan

Use a C compiler, zlib and curl. Reserve about 2 GB for temporary files. These commands replace the count tables here. They keep raw data in a temporary directory. Check the [input hashes](sources.csv). The live gene table can change. A different hash can change the controls.

```sh
W=$(mktemp -d)
python3 archive.py "$W"
curl -fsSL 'https://api.genome.ucsc.edu/getData/sequence?genome=rn7;chrom=chr20;start=54422979;end=54423625' -o "$W/rn7.json"
curl -fsSL 'https://api.genome.ucsc.edu/getData/sequence?genome=rn7;chrom=chr3;start=146226406;end=146228868' -o "$W/nnat.json"
curl -fsSL 'https://hgdownload.soe.ucsc.edu/goldenPath/rn7/database/ncbiRefSeq.txt.gz' -o "$W/rat.tsv.gz"
curl -fsSL -r 0-119999999 'https://hgdownload.soe.ucsc.edu/goldenPath/rn7/bigZips/rn7.2bit' -o "$W/rn7head.2bit"
cp ../pause/ctrl.py "$W/ctrl.py"
(cd "$W" && python3 ctrl.py)
python3 run.py "$W"
python3 analyze.py "$W"
python3 competition.py "$W"
python3 rat_reading.py
python3 check.py
python3 rat_reading.py --check
```

The [download script](archive.py) verifies the full compressed file against ENA. It can use an E008 prefix. In that case replace its command above with the following command. Use the same choice if resuming a transfer. We used this option. We also reused the verified control files.

```sh
python3 archive.py "$W" /path/to/SRR9596299.prefix.fastq.gz
```

## Inputs and coordinates

[ENA](https://www.ebi.ac.uk/ena/browser/view/SRR9596299) lists one monosome sample, Hippocampus_Monosome_03, PRJNA550323, [SRP211959](https://www.ebi.ac.uk/ena/browser/view/SRP211959). A monosome is a single ribosome. See [Biever and colleagues](https://doi.org/10.1126/science.aay4991). ENA uses the label adult hippocampus. The study methods describe four-week-old rats for profiling. We do not estimate age effects or the number of animals. There are no new biological samples.

The 129 bases of A include the stop signal. Rat A is at rn7 chr20, 54,423,437–54,423,565 on the plus strand. Human A is at hg38 chrX, 2,584,026–2,584,154 on the minus strand. Both intervals start at one and include both ends. We reversed and complemented [the human DNA](../../human.json). We checked both predictions against [E067](../animalstarts/sequences.csv). Positions in DNA start at zero relative to the first letter of A. Codon counts start at one.

## Original exact match and frame

[run.py](run.py) compiles and runs three searches. Each must process 31,248,323 records. The [original search](../../fullrat/exact.c) takes the first exact stretch of at least 21 letters in a full read. It reproduced locations, lengths and identical read groups for all [124 hits](../../fullrat/matches.csv). The first 19,666,465 reads contain the [73 earlier hits](../../rawcheck/matches.csv). The remaining 11,581,858 contain 51. See [selection.csv](selection.csv).

The P site holds the growing chain. An offset is the distance from the beginning of a full read to the estimated P site. Find the first ATCGTA tag at or after index 27. The tag index determines the offset. Add the offset to the reference match position and subtract the position of that match in the read. The remainder on division by three is the estimated frame. A remainder of zero fits A. In [assignment.csv](assignment.csv) the record number starts at one. The read and insert group numbers have meaning only in that table.

[ctrl.py](../pause/ctrl.py) selects complete coding transcripts from RefSeq on rat chromosomes 1 and 10. [rat_control.c](../public_methods/rat_control.c) matches letters 7–27 to unique 21-letter words near their starts and stops. Uniqueness applies only to this control table. We counted each combination of gene, distance, tag and full sequence once when estimating the start peaks. We used the first 15,000 control matches for the E008 check. The new calibration used all 120,596 control matches. Each tag group needs at least 150 distinct start observations. Its largest peak must be at least 1.4 times the next one. Its offset must be 11–20. A tied peak always fails.

The [original offsets](../pause/calibration.csv) for tags 34, 36, 38, 39, 40 and 41 were 15, 14, 15, 15, 16 and 16. [Recalibration](calibration.csv) retained only 38 and 39. Both retain offset 15. These tags correspond to inserts of 30 and 31 letters. The [stop controls](controls.csv) use P sites 27 to 9 letters before the first letter of a known stop. For distinct full reads and positions the original three control counts were 1,023, 397 and 376. In the full run they were 6,514, 2,594 and 2,394. With the new calibration they were 3,773, 1,225 and 1,660. These groups favor the expected frame. They allow errors in individual reads and shifts by a full codon.

[windows.csv](windows.csv) and [positions.csv](positions.csv) report raw observations, different full sequences, different trimmed sequences and occupied positions. Each sequence group retains its P position. Identical inserts can come from separate molecules. Different full reads can include technical changes outside the insert. None of the counts gives the number of independent molecules. [by_tag.csv](by_tag.csv) includes codons 2–34 by tag. Under E008, tag 39 alone gives 5, 0 and 9 different reads in the three frames. Tag 40 gives 6, 3 and 0. The new calibration removes tag 40.

## Test without selecting the answer

The [published methods](https://fileserver-az.core.ac.uk/download/pdf/387901673.pdf#page=36) describe a one-base cut and random groups of two and five bases. We used a simpler exact tag test and the rn7 reference. This differs from the paper's full mapping procedure. For tag index t we used the Python slice `s[3:t-5]`. In known genes, agreement with available reference bases rises from 44.7% at letter three to 95.2% at letter four. The fifth and sixth letters before the tag give 27.8% and 98.9%. These rates condition on an exact anchor. See [ends.csv](ends.csv).

[candidate.c](candidate.c) keeps inserts that use A, C, G and T and overlap A by at least 21 letters. Of 25,795,921 inserts that met the first length and alphabet rules, 123 had a possible placement. The test permits four different letters in the insert. The search uses four separate words of five letters. A single triplet can change at most two of these words. One extra difference can change one more. At least one word must match. This argument applies only to the specific pattern we tested.

[analyze.py](analyze.py) tests all eligible placements within A and 60 genomic bases on either side. It ignores the three letters of each complete tested codon. It permits at most one difference in the rest of the insert. We require one eligible placement and Phred quality of at least 20 at each of the three bases. This is a nominal error estimate of at most 1% per base. We found 117 reads with at least one accepted triplet. [calls.csv](calls.csv) lists each call. In [codons.csv](codons.csv), a human alternative means a different amino acid from rat that matches the human prediction. A matching amino acid with a different triplet counts for rat.

In the separate unmasked check we permitted one difference in the full trimmed insert. We accepted 110 placements. Of these, 108 had the same location in the exact search. The unmasked check gave 19, 6 and 12 different full reads in the three frames at codons 2–34. With the new offsets it gave 8, 2 and 11. See [screen.csv](screen.csv) and [windows.csv](windows.csv) under one_mm.

**Replacement control.** We placed all 64 possible codons at each of the six sites in 30-letter inserts. We tested each with zero and one extra difference. The [first simulation](replacements_original.csv) kept 640 of 768. At position 42 only 18 letters overlapped A. All 128 tests there failed the minimum overlap. We moved that window three bases toward the start. [The corrected test](replacements.csv) recovered all 768 including all human alternatives. It checks individual changes in a rat background. It cannot exclude linked changes, spliced reads or bias from a missing tag.

## Check of the position 29 conflict

[competition.py](competition.py) tests all accepted inserts against the three annotated rat *Nnat* messenger RNAs NM_001270867.1, NM_053601.2 and NM_181687.2. It counts differences over the full insert without gaps. The [sensitivity table](sensitivity.csv) applies the following rules in order. First require fewer differences to A than to *Nnat*. Next require at least three letters on each side of the tested codon. Finally require an exact match outside that codon. [conflicts.csv](conflicts.csv) includes all changed amino acids or equally good or better *Nnat* matches. This is a check of one competing gene. Many other genes remain untested.

The optional [lead search](discovery.py) explains why we selected *Nnat*. We searched for a 21-letter pattern in existing two-bit reference files. The short rat prefix lacked chromosome 3. The [human and mouse matches](discovery.csv) led to the [human NNAT annotation](https://api.genome.ucsc.edu/getData/track?genome=hg38;track=ncbiRefSeq;chrom=chr20;start=37521370;end=37521391). The search reads packed bases without filtering unknown-base blocks. Only the direct comparison with rat transcripts contributes to the rat read test. To repeat this optional search, use the files and hashes in [sources.csv](sources.csv). The two additional references total about 1.55 GB.

```sh
python3 discovery.py "$W/rn7head.2bit" /path/to/mm39.2bit /path/to/hg38.2bit
```

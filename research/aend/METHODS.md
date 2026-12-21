# Reproduce the test at the end of A

Use Python 3.11 or later. Only the standard library is required for this step. We used Python 3.13.5 and existing data. No new archives were downloaded. This calculation reuses E010, E058–E060. The positions use GRCh38 chromosome X, reverse strand, A first base 2,584,154. Equivalent X and Y matches count as one locus.

## Commands

Run in this directory. For offline table checks use only the last command. For the full run replace the first three paths. Use the [previous ribosome methods](../initiation/METHODS.md) to prepare refs.tsv, locations.tsv, hg38.2bit and the UCSC refGene table. The [original developmental scan](../history/early.md#human-neural-development) describes the six candidate files. Their folder layout and the relative paths in [ends.py](ends.py) are the same. Use the existing [frame controls](../frames/controls.csv). Compare the [candidate hashes](inputs.csv) and [input hashes](controls_sha.csv). The public FASTQ prefix is the first 13,415,689 bytes of the [ENA file](https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR568/008/SRR5680918/SRR5680918.fastq.gz). Only the first 625,507 complete records are read. Previously these were downloaded as part of E010.

```sh
set -e
analysis=/path/to/initiation-240
old=/path/to/data-containing-stem-neuron-and-aws-runs
annotations=/path/to/linc-refGene.gz
python3 ends.py "$analysis" "$old"
python3 control.py "$old/research/frames/SRR5680918.prefix.gz" "$analysis/hg38.2bit" "$annotations"
python3 check.py
```

## Neuron library checks

For [GSE180240](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE180240) use SRR19165065–67 as solvent libraries and SRR19165068–70 as treated libraries. [positions.csv](../initiation/positions.csv) supplies start, length and copy count. Recalculate the P site by adding the calibrated distance to the fragment start. The P site is where the growing chain attaches to the ribosome. E059 requires 100 control observations with at least 50% in one frame per length. The alternative E060 uses the first 24 matching bases and checks agreement in a separate half of the control genes. A calibrated count of zero means an unusable measurement. We show 21–38 bases as an extra check. These groups overlap.

In [neurons.csv](neurons.csv), the interior is +9 to +103, late is +105 to +125 and end is +117 to +125. The later two intervals cover one position in each frame per A codon. Phase 0 fits A. Phase 2 is the grouping of B but cannot establish B reading after its stop. Phase 1 is the third grouping. An end overlap means the retained fragment or 24-base anchor covers any base in the end interval. We also count different beginnings and shift positions by three bases in each direction. After the A stop we count +129 to +149. [windows.csv](windows.csv) shows starts in the possible late interval. All results are counts within one library. No reads across methods are added.

For the [recovery check](recovery.csv), use the E058 locus index and exact parser. Generate an ideal fragment for each codon, length and distance 10 through 15. Add three initial bases and an A tail to reach 50. Test the opposite strand as a negative control. The prior screen selects a read with this exact anchor. This simulation checks retention by the parser. The correct length and retention within the range are separate measurements.

## Developmental libraries

[GSE100007](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE100007) contains two libraries at each stage. See [inputs.csv](inputs.csv) for accessions. The [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC5759054/) describes removing three initial bases and a five-base molecular marker. We require the E010 five-base tag plus four adapter bases. The index is zero-based, so a tag at 36 implies 36 − 3 − 5 = 28 insert bases.

Use the E058 forward 21-base anchor at raw index 3. An anchor beginning at +89 to +116 can put a P site in +105 to +125 at a distance of 9 to 16 bases. For each run, require a complete insert match and a usable tag with at least 21 insert bases. Collapse by start, tag position and five-base marker. Rows in [anchors.csv](anchors.csv) with no tag index have no usable tag and are grouped by start. Other rows can look identical because we omit the marker. Report copies but count one group per passing marker. [copies.csv](copies.csv) checks the +107 candidate for otherwise identical reads with one different tag letter.

E010 used distinct whole reads in the control and placed the start of the anchor in the known coding frame. Choose the dominant phase among 100 or more observations per tag position. Use all distances of 9–16 that bring that phase to zero. A site that can be late under one distance may still be earlier at another. [stages.csv](stages.csv) shows all possibilities, including failures. [development.csv](development.csv) requires the stated threshold plus a full insert match.

After noticing the difference between the two controls, we reproduced the E010 result from the same 625,507 records. Use the longest complete NM coding sequence per gene on chromosome 19. For 1,390 genes keep positions from +45 up to, but excluding, coding length minus 66. Among these, keep only 21-base sequences with one occurrence. Match the exact tag at 36 and collapse identical 51-base reads as in E010. [influence.csv](influence.csv) counts distinct reads, markers and markers with all 28 reference letters matching at each position. Each row is one position, with the first coding base at zero. Failure of a full match can arise from several causes. It does not identify the true source of a fragment.

For the extra control, [control.py](control.py) selects the longest qualifying complete NM coding record per gene on human autosomes other than chromosome 19. Require 30 bases on either side and at least 303 coding bases including the stop. Exclude ambiguous references and check start and stop. Use the same 28-base inserts and marker groups from SRR5680918. Allow only a single matching position across the selected regions. Tally the phase from 40 bases after the start through 50 bases before the stop. Repeat with 21-base anchors and check chromosome 19 separately. [known.csv](known.csv) shows counts by fragment start relative to known starts and stops. Too few positions clustered near either end to set a reliable distance. This control changes the gene set, mapping and repeat rules. It does not isolate which change weakened phase agreement. It uses the same sample as E010.

The [offline check](check.py) recalculates the result tables from public derived data and checks the saved control counts. It cannot remap reads without the original local files.

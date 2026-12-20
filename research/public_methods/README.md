# Reproduce the RNA and ribosome checks

The four analyses use separate datasets. The commands below run from the folder that contains public_methods, tissue, othercells and pause. Each command needs an unused output folder.

## Requirements

Use Python 3.11 or later and curl. The rat and mouse analyses also need a C compiler named cc. The rat scan needs zlib and its development headers. The mouse scan needs vdb-dump from the [NCBI SRA Toolkit](https://github.com/ncbi/sra-tools). We used version 3.4.1. Put the program on PATH. Use a standard Python interpreter with assertions enabled.

The runner retrieves public source files in a private temporary folder. It checks lengths and checksums where available. It processes runs in sorted accession order and saves only the specified outputs. The runner removes its own temporary files when it exits. Use a local temporary folder with at least 4 GB free for the largest task. Do not publish temporary files or participant metadata. The mouse task transfers about 9 GB in total. No task uploads data.

```sh
python3 public_methods/reproduce.py gtex results-gtex
python3 public_methods/reproduce.py human results-human
python3 public_methods/reproduce.py rat results-rat
python3 public_methods/reproduce.py mouse results-mouse
```

The file [inputs.json](inputs.json) gives source URLs and checksums. If a source has changed, inspect the difference before you update a checksum. A server that ignores a byte range cannot reproduce the rat scan from prefixes. The program stops in that case.

## Human tissue and development

The marker is a negative-strand RNA join at human chromosome X positions 2,567,293 to 2,583,843 in GRCh38. We compare this join with all negative-strand joins that share the first coordinate. The two-join check uses only the marker and the join ending at 2,609,105. A matching join can occur on an RNA that lacks the 129-letter region. These tests do not measure complete RNA molecules or peptide production.

- **GTEx.** The [index](https://snaptron.cs.jhu.edu/gtexv2/snaptron?regions=chrX:2567293-2567294) and [metadata](https://snaptron.cs.jhu.edu/data/gtexv2/samples.tsv) give reads and donor codes. Rates use 100 million reads. We take the median for each donor and tissue. For shares, each sample needs five or more joins. The cortex had a higher marker share than covered skin in 119 of 123 donor pairs and than lower-leg skin in 140 of 143 pairs. Some donors occur in both comparisons. The output includes a separate RNA integrity threshold of 7. Cell composition can differ between tissues.
- **Development.** The [human SRA index](https://snaptron.cs.jhu.edu/srav3h/snaptron?regions=chrX:2567293-2567294) and [sample table](https://snaptron.cs.jhu.edu/data/srav3h/samples.tsv) give 316,449 runs. The study selection in compare.py is exploratory. Rates use 100 million sequencing spots. Compare rates within each study. In [one neural cell line](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE56785), day 18 had 4.32 times the day 0 marker rate and 3.89 times the total rate. The marker share changed from 15/19 to 112/130. In [68 matched cell lines from 34 donors](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE90749), marker rates decreased in 40 lines after liver differentiation and in 40 after fat differentiation. Most other pairs had no detectable signal at either stage. The means for this comparison combine repeat runs within a line. Rates for heart cells varied between studies.
- **Donor checks.** The human command also produces [donor_summary.csv](donor_summary.csv). The column comparison gives the initial stage. The final stage is neurons. Higher means a higher share in neurons. We sum reads for each donor and stage before computing a share. The minimum applies to each stage. [Supplementary Data 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC5738408.1/41467_2017_2330_MOESM5_ESM.xlsx) gives the corrected genotype and 18 excluded samples in [SRP124299](https://pmc.ncbi.nlm.nih.gov/articles/PMC5738408/). Of 76 accepted samples, 75 occur in the index. We found 18 corrected donor groups in the supplement. The text reports 19. At five or more joins in each stage, 15 of 18 groups had a higher share in neurons than in precursors. The check without R-suffix repeats gives the same direction in 15 of 18. In [SRP056822](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE67528), 13 patients have all three stages. The share increased in 9 of 13 from precursor to neuron. Restriction to complete clones and removal of a repeat gave 8 increases in 12 patients. A consistent increase from induced stem cells to neurons was absent. Metadata do not verify genetic identity independently.

## Rat ribosome estimates

The rat command uses four incomplete ENA FASTQ files. It retrieves the exact compressed prefixes in inputs.json. It checks each prefix MD5 and counts complete read records. It also retrieves the first 120 million bytes of [rn7](https://hgdownload.soe.ucsc.edu/goldenPath/rn7/bigZips/rn7.2bit), the [gene table](https://hgdownload.soe.ucsc.edu/goldenPath/rn7/database/ncbiRefSeq.txt.gz) and the chromosome 20 region from UCSC. The estimator uses the first 15,000 control hits at most per run before duplicate removal. The program rat_control.c looks up read words without inserting them into the control table. We verified every control row used against the original scan.

The most common distance to known start codons on chromosomes 1 and 10 estimates the ribosome P site. We group reads by the position of the end tag. A group needs at least 150 start observations. Its peak must exceed or equal 1.4 times the next count, at a distance of 11 to 20 letters. Of the two [hippocampal monosome](https://www.ebi.ac.uk/ena/browser/view/SRP211959) prefixes, one peaks at 35 and one at 36. The [cultured neuron](https://www.ebi.ac.uk/ena/browser/view/SRP264878) prefixes give only three usable reads in total. The A site lies one codon later.

The full-run check uses [124 saved matches](rat_full_coordinates.csv) from SRR9596299. The prefix is part of the same run. It cannot count as independent evidence. Positions use zero-based coordinates and lack end tags. Fixed offsets of 14, 15 and 16 give peaks at 35, 30 and 31 within codons 27 to 41. This does not establish a reproducible pause. For an additional 628 MB transfer, the following command repeats the rat analysis and checks every saved row against the complete archive.

```sh
python3 public_methods/reproduce.py rat-full results-rat-verified
```

## Mouse RNA structure

The mouse task uses five [MinION runs](https://www.ebi.ac.uk/ena/browser/view/SRP321063) and [chromosome 7](https://www.ncbi.nlm.nih.gov/nuccore/OZ077248.1?from=489541&to=497540) with a chromosome 15 control. It verifies each archive by MD5 and checks read and base totals. The [study](https://www.nature.com/articles/s41597-022-01165-0) pooled amplified cDNA by stage. The output mouse_long.md describes the matching rules. Nine of 12,388,039 reads passed the strict recipe and two-join test. Six covered all 129 positions. No single read matched every letter exactly.

At each position at least four of six reads supported the predicted letter. Thirteen substitutions, eight deletions and 15 inserted letters in ten events occurred across the reads. No insertion had majority support. Using each aligned read as the template gave three exact consensus sequences and three with one or two uncertain calls. Selection and extraction depended on the reference. The data cannot establish the number of independent molecules.

Two adult reads support a candidate join after position 492818 to 493313. Their alignments begin too late to show whether the complete recipe is absent. In upstream.csv, inspect the alignment score gain and the length of the upstream alignment. A zero gain does not support a different first exon. Sparse reads do not establish changes with age.

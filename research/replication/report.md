# Independent human long-read tests

The original atlas used two LINC03112 transcript models. Their first exons differ. The model with both recipes joins position 2583844 to 2567292 on the reverse strand in GRCh38. The other joins 2609106 to 2567292. A join alone cannot establish where the RNA starts.

## Human forebrain organoids

The [organoid study](https://pmc.ncbi.nlm.nih.gov/articles/PMC10842930/) used three cell lines for long reads. Each line contributed one age. The [processed files](https://github.com/yalanyang/scIso-seq_organoids/tree/main/OUTPUT) combine these samples. The table gives the FL count for each collapsed model.

| Model | Count | A region | B region |
|---|---:|---|---|
| PB.145791.1 | 7 | Complete | Complete |
| PB.152461.1 | 3 | Complete | Start missing |

Both models use the expected join. Both reference chromosomes have identical sequence across A and B. The chromosome labels cannot identify the chromosome of origin reliably. The shorter model may result from incomplete capture of the RNA start. We have no per-donor counts for these two models. We cannot claim that every read includes the full model sequence. No stem cell comparison is available. This confirms the RNA structure in another study. It cannot confirm the change from 3% to 79%.

## Developing cortex

The [published fetal cortex models](https://github.com/gandallab/Dev_Brain_IsoSeq/tree/main/data) contain no retained exon at this location in the bulk or combined single-cell and bulk annotations. The GRCh37 markers on chromosome X are 81,959 bases below the GRCh38 positions. Four reference sequences independently confirm the shift. The chromosome Y check accounts for the additional 50,000-base shift. This dataset gives no denominator. The absence of retained models does not establish RNA absence.

## ENCODE

The [PGP1 stem cells](https://www.encodeproject.org/experiments/ENCSR676IWT/) and [PGP1 cortical neurons](https://www.encodeproject.org/experiments/ENCSR257JBF/) come from donor ENCDO336AAA. Each stage has two files from one biological replicate. We counted primary alignments from both sex chromosomes. Filtered and unfiltered files overlap and must remain separate. All eight files passed the ENCODE MD5 check.

The filtered files contain two stem cell reads with the other join. Neither filtered neuron file has a read with either join.

The unfiltered files gave the same result. I checked 1,686,078 primary mapped stem cell reads and 1,485,487 primary mapped neuron reads. The neuron denominator is zero. This experiment cannot establish a developmental change.

## Reproduction

Run `sh restore.sh` in this folder. The script requires network access and approximately 2.8 GB of free space. It uses saved public metadata, reference sequence data, the project RNA reference files and the original study downloads. The CSV files retain the locus results. The two large cortex annotation files and the ENCODE alignment files can be downloaded again.

## Additional Oxford Nanopore comparison

The [NGN3m study](https://pmc.ncbi.nlm.nih.gov/articles/PMC11219738/) used the same PGP1 donor as the ENCODE comparison. [GSE245324](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE245324) provides three libraries each at days 0, 3 and 5. Its processed annotation contains 1,496 X models and 58 Y models. The first starts are at X 2,828,928 and Y 2,841,588. Neither chromosome contains any retained model in the first pseudoautosomal region. No model overlaps our target. There is no denominator for the comparison. This tells us nothing about biological absence. The raw sequencing data were not analyzed.

The commands `sh fetch_ont.sh` and `python3 ont.py` reproduce this check. The file ont_manifest.csv gives the URLs and checksums. The file bam_manifest.csv lists all eight ENCODE files and verified checksums.

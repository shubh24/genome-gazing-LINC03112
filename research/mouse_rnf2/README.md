# Does the 129-base RNA sequence persist after the Rnf2 change?

**Yes, in newborn mouse hippocampus.** Both conditional knockout samples had many RNA fragments with the target sequence. The average rate was 7% lower than in controls. The two groups overlap. The data give little support for a large effect on target RNA abundance across this tissue at birth.

The [original study](https://www.nature.com/articles/s41467-023-42322-2) used Emx1-Cre to disrupt *Rnf2*, which encodes the Ring1B protein. The [GEO study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE222464) includes two control and two mutant RNA libraries from the hippocampus on the day of birth. The [reporting summary, page 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC10576813.1/41467_2023_42322_MOESM3_ESM.pdf#page=2) identifies each replicate as a separate mouse sample. The controls have the genotype label `Rnf2fl/+ or Rnf2fl/fl`. The records do not identify the exact control genotype for each sample.

## Target RNA

We checked all 82,530,472 read pairs. Each pair contains two 150-base reads. A match requires at least 30 consecutive bases of the [mouse target](../mouse/report.md) in one read. We counted each pair once per test. The last two columns show subsets of the matches. These subsets can overlap.

| Sample | Run | Matching pairs | Per 100 million pairs | Also match a junction sequence | Have all 129 bases in one read |
|---|---|---:|---:|---:|---:|
| Control 1 | SRR24219244 | 85 | 433.7 | 63 | 10 |
| Control 2 | SRR24219243 | 77 | 372.6 | 60 | 19 |
| Mutant 1 | SRR24219242 | 77 | 363.6 | 60 | 15 |
| Mutant 2 | SRR24219241 | 81 | 384.1 | 68 | 18 |

Each library has equal weight in the [mean rates](summary.csv). The control rate was 403.2 matches per 100 million pairs. The mutant rate was 373.8. When we also required a match to a short splice junction sequence in the pair, the rates were 305.9 and 302.9. A splice junction connects two parts of the RNA after the cell removes the section between them.

The exact match threshold affects the small difference between groups. The mutant to control ratio was 0.82 at 60 bases, 1.01 at 90 bases and 1.09 at 129 bases. Repeated read sequences could come from the same molecule. Counting distinct pair sequences gave a ratio of 0.93.

The later region of this RNA had 94 and 45 matches in controls and 121 and 125 in mutants. This difference merits a second study. The control counts differ by more than a factor of two. We cannot use those counts to estimate the fraction of transcripts that include the target. The two regions can occur in the same pair.

## Did the Rnf2 change occur?

The study targeted *Rnf2* exons 3 and 4 for deletion. See [Supplementary Figure 11h](https://pmc-oa-opendata.s3.amazonaws.com/PMC10576813.1/41467_2023_42322_MOESM1_ESM.pdf). We checked *Rnf2* separately in the same four raw files. An exon is a section that can form part of an RNA. We numbered the exons in transcript order using [NM_011277.3](https://www.ncbi.nlm.nih.gov/nuccore/NM_011277.3). Both mutants had many reads that joined exon 2 directly to exon 5. Neither control had this join.

| Sample | Pairs with exon 3 | Pairs with exon 4 | Pairs with exon 2 joined to exon 5 | Published Rnf2 RNA level (FPKM) |
|---|---:|---:|---:|---:|
| Control 1 | 208 | 240 | 0 | 32.26 |
| Control 2 | 245 | 264 | 0 | 30.82 |
| Mutant 1 | 59 | 57 | 104 | 28.49 |
| Mutant 2 | 12 | 10 | 146 | 27.79 |

The mean rates for exons 3 and 4 fell by 85% and 87% after adjustment for library size. The [published gene level estimate](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE222nnn/GSE222464/suppl/GSE222464_P0_HP_Rnf2_gene_fpkm.txt.gz) fell by only 11%. Other parts of *Rnf2* RNA remain abundant. FPKM measures fragments per kilobase per million mapped reads.

This check confirms a large change in the structure of *Rnf2* RNA. It cannot measure loss of protein in each cell. Mutant 1 retains more exon 3 and 4 signal than mutant 2. The tissue contains many types of cells. A change in one cell type or at an earlier stage could be difficult to see. With only two libraries per group, this study cannot rule out smaller effects. RNA data alone cannot show a direct regulatory link, peptide production or ribosome pausing.

## Methods and reproduction

[Manifest](manifest.csv) links the samples to runs and NCBI checksums. [Verification](verified.csv) records archive sizes, checksums, read counts and candidate file hashes. All checks passed.

The [shared analysis](../gse222464/count.py) tests both orientations of each read separately. The target is at bases 492541–492669 of [OZ077248.1](https://www.ncbi.nlm.nih.gov/nuccore/OZ077248.1?from=489541&to=497540). The splice test requires 12 exact bases on each side of a previously observed join. One 12-base sequence on the right side occurs at two local positions. The short match cannot identify the exact junction on its own. The first pass screens for 21 consecutive genomic bases with at least three different bases. Any 30-base target match passes this screen. A junction alone could fail the screen.

The separate *Rnf2* search uses the [mm10 reference exons](reference.csv) from UCSC. Coordinates start at zero and exclude the end position. The [control scan](control.py) tests every exon and every forward exon pair in transcript order. An exon match requires 40 exact bases. A join requires 40 exact bases across the junction with at least 12 on each side. The first pass uses the initial 21 bases of each possible match in each orientation. [All counts](control.csv) include a pair at most once per feature. These exact searches do not establish uniqueness across the genome.

We also repeated the [longer join search](../mouse_kdm2b/local_joins.py) with at least 21 bases on each side. The [results](local_joins.csv) confirm the first join in all four samples. No detected join skips the 129 bases. The search cannot detect a different RNA start that omits them.

Run from this directory with Python 3.11 or later, curl, a C compiler named cc and the SRA Toolkit program vdb-dump. Use a new work directory outside Git. Allow at least 10 GB of free space. The four archives total 8,255,242,165 bytes. The commands download the data and regenerate the tables.

```sh
work=$(mktemp -d)
python3 metadata.py "$work"
python3 verify.py "$work"
python3 control.py "$work"
python3 ../gse222464/count.py "$work"
python3 -B summarize.py "$work"
python3 local_check.py "$work"
```

# Mouse RNA analysis in GSE222464

## Question and prediction

Does disruption of either regulator increase RNA that contains the mouse counterpart of the human 129 bases? A regulator that limits this RNA in many cells should give a clear increase after disruption. A preferential increase over the 129 bases relative to later sections would warrant a search for a change in RNA structure. The measurements cannot give the fraction of complete RNA molecules that contain the sequence.

## Study and materials

The [study](https://www.nature.com/articles/s41467-023-42322-2) used a genetic change in cells of the Emx1 lineage. This is a group of developing cells and their descendants. Other cells remain in the tissue. The [authors](https://pmc-oa-opendata.s3.amazonaws.com/PMC10576813.1/41467_2023_42322_MOESM3_ESM.pdf#page=2) identify replicates as distinct mouse samples. We use one measurement per sequencing library. The sample records do not establish which mice share a litter.

- [GSE222464](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE222464) and [PRJNA922155](https://www.ebi.ac.uk/ena/browser/view/PRJNA922155) identify 18 paired RNA runs. The [run table](runs.tsv) gives study labels, counts and ENA FASTQ metadata. Each pair consists of two reads of 150 bases. The analysis used the SRA archives on AWS. These have different checksums from the FASTQ files.
- [Rnf2](../mouse_rnf2/README.md) has four libraries from newborn hippocampus. The intended deletion affects exons 3 and 4. An exon is a section that can remain in the finished RNA.
- [Kdm2b](../mouse_kdm2b/README.md) has six hippocampus libraries, four cortex libraries and four libraries from cells grown as neurospheres. Neurospheres are clusters of cells grown from hippocampal precursors. The deletion affects exon 13. It removes the CxxC region that helps the protein bind DNA. Other parts remain.
- The reference is [mouse chromosome 7, OZ077248.1](https://www.ncbi.nlm.nih.gov/nuccore/OZ077248.1?from=489541&to=497540) in GCA_964188535.1. The [saved sequence](../mouse/window.txt) spans 489541–497540. The file SHA-256 is `138eed323a8a746317735c26820ce36656d3198fbeda4bdc436a8cb3e51224a4`. The target spans 492541–492669, including both ends. We use the mouse letters. The human and mouse RNA models need not have identical boundaries.

## Count rules

The [scanner](run.py) uses [pairscan.c](../../development/pairscan.c) with a 300-base input length check. It searches each read separately. The [first pass](../mouse/keys.py) keeps pairs with an exact match of 21 bases in the reference window in either orientation. A match must contain at least three different DNA letters. Each possible 30-base match in the five measurement regions contains such a match. The program checks the total input against ENA. It saves a SHA-256 checksum for each candidate file.

The [second pass](count.py) counts a pair once for each test that it passes. A read must match the reference exactly for the stated length. We use both orientations. We do not join the end of one read to the start of the other. The columns of [counts.csv](counts.csv) can overlap.

| Column | Test |
|---|---|
| A30 | Primary comparison. At least 30 consecutive target bases in either read. |
| A40, A60, A90, A129 | Same rule with longer exact matches. A129 requires the entire target in one read. |
| distinct | Number of different ordered read pair sequences among A30 matches. This reduces repeated sequences. It cannot count original molecules. |
| covered | Number of target positions that have at least one exact match of 30 bases. |
| middle, late | At least 30 consecutive matches to positions 493317–493435 or 493641–493769. |
| upstream, intron | Same test for 492241–492369 or 492791–492919. The second region has many repeats. Neither is a reliable measure of background across the genome. |
| A_downstream | A30 and a match to the middle or late region in the same pair. |
| join1, join2 | At least 12 exact bases on both sides of a join in the [previous mouse study](../mouse/report.md). The first join links 492712 to 493313 or 493317. The second links 493435 to 493619. |
| A_join | A30 and at least one of these short join matches in the same pair. |
| first21 | First join with at least 21 exact bases on each side. |
| A_first21, A129_first21 | The same pair has a first21 match and the indicated target match. |
| per100M | A30 times 100 million divided by all input pairs in that sample. |

We added the 21-base join check after finding a repeated 12-base sequence. The 12 bases at 493317 also occur at 493011. Both arms of each longer first join match only once within the 8,000-base window. All 100 target words of length 30 also occur only once in this window. We did not establish uniqueness across the genome. A short join alone can escape the initial screen. Each A30 or first21 match passes it. Exact matching can miss variants or sequencing errors.

After the first comparisons, we also checked all 100 possible 30-base intervals across the 129 bases. [Window counts](window_counts.csv) give the number of pairs for each starting position, from 1 to 100. Each pair counts once per interval. [Window comparisons](windows.csv) give the mean rates and ratios. These intervals overlap. They cannot serve as independent samples.

## Comparisons and limits

[Summary code](summarize.py) uses the arithmetic mean of the library rates in each group. A ratio is the mutant mean divided by the control mean. A blank means the denominator is zero. Each tissue and genetic change has its own control. There is no pooling across comparisons. Raw totals accompany the rates for verification. The total pairs are sequencing observations, not independent animals.

The last four columns of [summary.csv](summary.csv) describe sensitivity to small samples. We omit each library in turn and give the smallest and largest remaining ratios. This range is not a confidence interval. We also count equal-sized group assignments that give at least as large an absolute difference in mean rates. Even the most extreme split has a second assignment with the labels reversed. The smallest possible fraction is 2/6 for two samples per group and 2/20 for three. This check assumes exchangeable samples. It cannot establish equal effects or rule out a change in one cell type. The extra tests use the same animals.

## Repeat the analysis

Use Python 3.11 or later with assertions on, curl, a C compiler named cc and SRA Toolkit vdb-dump on PATH. We used Python 3.13.5 and vdb-dump 3.4.1. Allow 50 GB of free disk space. The archives total 42,052,149,132 bytes. Run from this directory in a clean copy. Use empty temporary directories. The commands replace output tables.

```sh
r=$(mktemp -d)
k=$(mktemp -d)
curl -fsSL 'https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA922155&result=read_run&fields=run_accession,sample_alias,sample_title,library_layout,read_count,base_count,fastq_bytes,fastq_ftp,fastq_md5&format=tsv' -o "$r/ena.tsv"
diff <(sort runs.tsv) <(sort "$r/ena.tsv")
(cd ../mouse_rnf2 && python3 metadata.py "$r" && python3 verify.py "$r" && python3 control.py "$r" && python3 summarize.py "$r")
(cd ../mouse_kdm2b && python3 samples.py "$k" && python3 totals.py "$k" && python3 fetch_scan.py "$k" && python3 junctions.py "$k" "$k/kref.json")
python3 count.py "$r" "$k" > counts.csv
python3 audit.py "$r" "$k"
python3 windows.py "$r" "$k"
python3 ../mouse_rnf2/local_check.py "$r"
python3 ../mouse_kdm2b/local_joins.py "$k"
python3 summarize.py
python3 draw.py
```

Use Bash or Zsh for the table comparison. See the two regulator reports for additional checks. Run `python3 audit.py` without directories for synthetic tests. They check both orientations, every possible 30-base target position and the boundary between mates. With directories, the [audit](audit.py) uses a second search method on the saved candidates. It checks the five target thresholds, distinct sequences and target matches with joins. It does not repeat the initial search of raw reads. The final two commands require only the saved count table and the scripts.

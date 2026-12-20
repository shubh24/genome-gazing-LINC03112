# Does NGN2 bind near either RNA start?

**The published NGN2 binding peaks give no evidence for direct binding near either start at 24 or 48 hours.** Both regions already show accessible DNA in stem cells in another study. The relative accessibility changes in early neurons. These findings leave room for indirect regulation.

## Two candidate starts

The [RNA models](../longreads/locus.gtf) use different first exons on the reverse strand of GRCh38. PB.107472.768 starts at X 2,584,611 and contains the 129 letters. PB.107472.770 starts at X 2,609,183 and lacks them. We used one-based coordinates. Both [classification records](../longreads/models.csv) have within_CAGE_peak set to true. CAGE detects capped RNA starts. These flags provide support for start regions. They give no counts by stage. The atlas also lists a nearby opposite-strand transcript at the second site.

## Direct binding

We checked the four wild-type NGN2 ChIP-seq peak lists from [GSE201655](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE201655). The human ZIP13K2 cells are a different system from the original RNA atlas. Each time has two replicates in one cell line.

- The files contain 32,926 to 40,572 peaks each. They include 503 to 658 on X.
- No peak lies within 1,000 or 5,000 bases of either start. We also checked Y at the same pseudoautosomal coordinates. The X and Y checks are not independent.
- The closest X peak to the start with the recipe lies 30,132 bases away across all four files. In three files a peak lies about 5,600 bases from the other start. Distance cannot identify the target gene.

We calculated distance to the nearest base of each published interval. The narrowPeak start is zero-based and the end is exclusive. See [all distances and sources](binding.csv). These are peak calls. A weak signal, a different time, a distant regulatory site or a mapping issue could escape detection.

## DNA accessibility

The [ENCODE registry](https://api.genome.ucsc.edu/getData/track?genome=hg38;track=encodeCcreCombined;chrom=chrX;start=2583000;end=2610500) has a promoter-like region over the start without the recipe. Two enhancer-like regions flank the other start at distances of 173 and 180 bases. These [annotations](elements.csv) combine cell types. They cannot establish which region controls LINC03112.

We then used the ATAC-seq tables from [GSE135131](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE135131). The [study protocol](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3986462) describes early induced neurons on day 6. Both starts overlap broad peaks in both stage tables. For each of the three matched control labels we divided the reported value at the peak with the recipe start by the value at the other peak. We excluded the deletion group.

| Control column in source order | Stem cells | Early neurons | Stem cells per-base ratio | Early neurons per-base ratio |
|---|---:|---:|---:|---:|
| 1 | 0.515 | 0.849 | 0.437 | 0.636 |
| 2 | 0.483 | 0.692 | 0.411 | 0.518 |
| 3 | 0.595 | 0.712 | 0.505 | 0.533 |

Each ratio increased. We also divided each value by the peak width before we calculated the last two columns. The peak boundaries differ between stages. Width adjustment cannot correct all differences. The [peak tables](access.csv) were designed for a comparison of genotypes within each stage. Their published significance tests do not test development. This comparison is exploratory. It cannot measure transcription rates or the proportion of complete RNA versions.

## Reproduction and next test

From this directory run `python3 check.py` and `python3 access.py` with curl and Python 3.11 or later. The programs read public files in memory. They save interval summaries and source file hashes. A later registry release may change the annotations.

For a direct test of start use, compare strand-specific capped RNA counts at both sites across matched development stages. Compare the results with RNA decay data. Changes in RNA lifetime can also change the observed proportions.

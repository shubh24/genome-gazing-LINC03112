# RING1 and RNF2 methods

Run from research/ringpair in a clean working copy. Use Python 3.11 or later with assertions enabled, curl, a C compiler named cc and SRA Toolkit vdb-dump. We used pyBigWig 0.3.30 with remote access enabled and vdb-dump 3.4.1. Python scripts write the result tables here. Keep the working data outside Git. Use an empty temporary directory and allow 25 GB for the six H9 downloads and derived files.

```sh
work=$(mktemp -d)
python3 -c 'import pyBigWig; assert pyBigWig.remote'
python3 search.py
python3 fetch.py "$work"
python3 tracks.py "$work"
python3 quantify.py "$work"
python3 nascent.py "$work"
python3 npc.py "$work"
python3 h9metadata.py "$work"
python3 h9binding.py "$work"
python3 h9fetch.py "$work"
python3 h9scan.py "$work"
python3 h9summary.py "$work"
python3 verify.py
```

The last command and `python3 h9summary.py` without a work directory use only the saved tables. All underlying data are from independent research groups. Some measurements repeat earlier analyses. The tests were exploratory. We did not test statistical significance or assign changes to a particular cell within a culture.

## Public RNA tracks and gene tables

[Search terms](search.py) use the two names of each protein, human RNA profiling and stem cell or HAP1 labels. The [search results](search.csv) give 25 and four series, respectively, on 20 December 2026. We also searched for RING1A/B double knockouts in human cells. This is a targeted search. Mixed-species projects, superseries, chromatin measurements and unrelated perturbations can appear. The title counts do not indicate eligibility. We found no independent H1 study with a matched four-way comparison. The absence of a match does not rule one out.

[ENA](https://www.ebi.ac.uk/ena/browser/home) supplied the sample labels and read counts. The [GEO counts repository](https://ftp.ncbi.nlm.nih.gov/geo/rnaseq_counts/) supplied gene TPM tables on the GRCh38.p13 reference. See [checksums](checksums.csv). We used the NCBI annotation to verify gene symbols. It uses LOC101928092 for LINC03112. One RNA value for the whole gene cannot establish which RNA version changed.

- [GSE175676](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE175676), SRP321650. We measured all 22 HEK293FT libraries. The main comparisons include 12 libraries with relevant changes or controls. We excluded the EED, EZH, LAS1L and NOL9 treatments from these comparisons. The [sample records](hek_sources.csv) distinguish neutral short interfering RNA (siNC) from no short RNA. We verified those records against the sample titles. The two libraries per group need not be independent cell lines. Mean coverage uses each library once. GEO reports RPGC normalization. This expresses coverage relative to a sequencing depth of one genome equivalent. Some deposited values cover blocks of bases. They do not count individual fragments.
- [GSE175675](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE175675), SRP321649. We checked all six published PRO-seq tracks. PRO-seq measures where the RNA copying machinery is active. Each pair of sample records supplies a forward file and a reverse file. Despite replicate labels, we retained the two directions separately. The table reports mean values in the original files. The text adds the X and Y values within a direction. We cannot verify how the authors combined the original replicates into tracks. We did not treat these values as measurements of mature RNA. The 501-base windows center on the two proposed starts.
- [GSE110142](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE110142), SRP132194. We used the RING1B knockout samples R_1 and R_2, controls W_1 and W_2, and two additional wild type samples WT_1 and WT_2. Each library used paired reads of 101 bases. We excluded the other perturbations and differently sequenced libraries. [GSE119538](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE119538), SRP159677, has four single-read libraries of 51 bases each. Two have an additional BAP1 deletion. We retained all four and made no cross-study ratio. We used [Recount3 coverage](../neural/parallel.py) and divided the mean depth by the library's aligned bases in billions.
- [GSE104690](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE104690), SRP119523. The new marker panel uses NCBI gene values for 25 H1 RNA libraries. For the two seven-day series, we added the [earlier local values](../brake/runs.csv). Those use a 1,264-base shared interval that starts one base before the 1,263-base interval below. Study selection followed the earlier screen. The marker panel is descriptive and cannot identify cell fate.

We calculated mean signal by multiplying each track value by the length of its overlap and dividing the sum by the interval length. Gaps contribute zero. We added X and Y signal at corresponding locations. The same sequence can align to either chromosome. The sum cannot identify chromosome of origin. We also saved the separate values over the target. The following intervals include both ends.

| Region | GRCh38 X and Y | GRCh37 X |
|---|---|---|
| Target | 2584026–2584154 | 2502067–2502195 |
| First exon with target | 2583844–2584611 | 2501885–2502652 |
| Shared section | 2566030–2567292 | 2484071–2485333 |
| Other first exon | 2609106–2609183 | 2527147–2527224 |

We verified all four X positions with [Ensembl mapping](https://rest.ensembl.org/map/human/GRCh38/X:2584026..2584154:1/GRCh37?content-type=application/json). The HEK293FT tracks use hg19 (GRCh37). The matching hg19 Y interval starts 50,000 bases earlier than X. Recount3 uses GRCh38. The other first exon overlaps an opposite-strand model. Its coverage cannot count the alternative transcript.

## H9 neural precursors

[GSE252447](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE252447), PRJNA1060671, has 15 libraries. The [gene table](npc.csv) gives all 15 with two missing NCBI columns left blank. The TPM source file has SHA-256 `eddac71e49aa209165fc52b6f291a8b32faeaf1603525d29b917e4c769624e6d`. We used the six wild type and RING1 knockout samples for the raw test. The nine remaining samples have amino acid changes. They do not represent full gene loss. No Recount3 coverage objects appeared under SRP481093 in the human SRA bucket. None of the six original [STAR gene count tables](h9_author.csv) included a row named LINC03112 or LOC101928092. The author counts use column two, the unstranded count. Zeros and missing rows have different meanings.

The [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC11387726/) reports three biological replicates per genotype across two independent differentiations. They come from one H9 cell line. The [supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC11387726.1/41467_2024_52292_MOESM5_ESM.xls) and source filenames contain sample identifiers ending in a or b. This suffix also separates low and high PAX6 counts. We show an exploratory comparison within each suffix. It cannot replace the authors' formal batch adjustment. We did not assume that matching replicate numbers identify paired samples.

[H9 archive sizes and MD5 checksums](h9_manifest.csv) come from NCBI. We used AWS files. We fetched some slow downloads in parallel byte ranges. The supplied script can resume the same full archives. We verified file sizes and checksums before analysis. [The scanner](h9scan.py) reads every pair, verifies the total and uses the [same C scanner](../../development/pairscan.c) as the mouse study with the 300-base length check. The two 150-base reads remain separate. Both orientations count. Every qualifying exact match includes one of the 21-base search keys. The scan saves only candidate pairs outside Git.

The [human reference](../../rna-pairs/fields.py) and [shared sequence](../../development/last.json) use hg38. The search counts one pair per feature. Features can overlap. A30 is a match of 30 consecutive target bases in a single read. A40, A60, A90 and A129 require longer matches. The other exon counts require 30 bases anywhere within the indicated section. Shared129 uses the last 129 genomic bases of the shared exon. The two background intervals on X are 2583505–2583633 and 2584701–2584829. The six joins connect position 2567292 to the first base after the listed coordinate. We require either 12 or 21 bases on each side. The join labeled 2583843 marks the first exon that can contain the target. The join labeled 2609105 marks the alternative first exon. Short reads cannot confirm every base of a complete RNA version. A distinct pair is one distinct ordered sequence of both reads. It need not represent a different starting molecule. Exact matching misses mismatches and does not prove genome-wide uniqueness.

The controls use 40 exact bases from each NCBI coding sequence. References are NM_000280.6 (PAX6), NM_005986.3 (SOX1), NM_007212.4 (RNF2) and NM_002931.4 (RING1). The local RING1 check tests every single-base deletion from coding positions 250 to 310, inclusive. It compares a 111-base reference segment with 110-base variants and repeats the test with 20 flanking bases. Adjacent bases in the same run can describe one identical deletion. Do not add these overlapping counts. The separate [audit](h9summary.py) tests the target and the two main joins again in candidate files. It also checks the 16 bases at positions 280–295 with fixed 21-base matches on each side. This analysis of RNA cannot establish a DNA genotype.

[H9 coverage tracks](h9_binding.csv) come from [GSE252485](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE252485). The files pool replicates. We measured hg38 chrX mean coverage at each RNA start with 250 bases on each side, the target and the full locus (2566028–2609183). The two 10,000-base checks span 2770001–2780000 and 2782001–2792000. The first published X binding interval spans 3345168–3347402. The merged BED file has SHA-256 `20454ea73f08998ad20fadd0a9d7e340fe070db8429b6c8eead171883dd76e59`. The RING1 and RNF2 tracks use counts per 10 million filtered mapped reads. The H2A tracks use a reference spike to scale the signal. We do not compare their absolute units.

[Sample rates](h9_rates.csv) equal the matching pairs divided by all pairs in a library and multiplied by 100 million. The main comparison gives each library equal weight. The suffix comparison gives each suffix mean equal weight. The ratio divides the RING1 loss mean by the control mean. A blank ratio indicates a zero denominator. We used the 12-base join rule for the main RNA join comparison. The table includes the 21-base check. Where we compare PAX6 rates between groups, we used our own 40-base search of the PAX6 sequence. The unadjusted PAX6 column in the report gives the original study counts.

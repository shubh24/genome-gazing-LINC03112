# Reproduce the RNA lifetime checks

The [plan](PLAN.md) separates the initial study screen, the indirect comparison and the follow-up controls. These are exploratory analyses. We did no new laboratory experiment. Use Python 3.13, its standard library and curl.

## RNA end measurements

We obtained the gene counts, RNA end counts, and the corresponding abundance and transcription rate tables for GSE212990 and GSE191168. [Source files](sources.csv) gives the URLs and SHA-256 digests for all eight GEO files and three quality tables. The [precursor protocol](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6568174) and [neuron protocol](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5740334) use hg38 and PolyA_DB version 3. The study measured the ends of RNA copies. The [published account](https://pmc.ncbi.nlm.nih.gov/articles/PMC10002768/) describes the link between the two series. We searched all table rows. We did not contrast genotypes, assume that different series were matched donors or combine their counts.

[rates.py](rates.py) searches for LINC03112, ENSG00000289007, its Y suffix, 101928092 and LOC101928092. It removes version suffixes. We also searched for any measurement region overlapping the end of either retained atlas model, at X or Y 2,566,028 through 2,567,292. We included both endpoints. The tables have no overlap with this window even without a strand requirement. In the entire GENCODE 47 span of 2,566,022 through 2,609,292 the only region was 2,576,063 to 2,576,094 on Y. The count tables marked it as intergenic. It is absent in the rate tables. It lies inside the intron removed from both models. We excluded that interval in the indirect test. GAPDH checked that each reference cell type had at least one positive rate estimate. XG checked for records from the X chromosome. [rates.csv](rates.csv) gives counts of table rows, not counts of molecules. A missing entry can be a consequence of the annotation or measurement method.

## Compare bases in retained and removed sections

We used [the two atlas models](../longreads/locus.gtf) and [GENCODE 47](https://www.gencodegenes.org/human/release_47.html). We reused the 186 sequencing runs in E055. This includes 63 runs from GSE67528, 75 from GSE106589 and 48 from GSE61476. Follow the [earlier selection and exclusions](../synthesis/METHODS.md) and [group checks](../othercells/donor_check.md). We used the same 12 matched donors and 18 corrected groups as in the previous precursor comparison. The 3D cultures include relatives. We did not treat paired comparisons, donors, samples and runs as interchangeable.

The idea of comparing exons and introns follows [Gaidatzis and colleagues](https://www.nature.com/articles/nbt.3269). This is a descriptive calculation at one gene. There is no genome-wide model fit. All following intervals use zero-based coordinates and exclude the upper bound.

- [split.py](split.py) starts from 2,567,292 to 2,583,843, which both atlas models remove. It subtracts every GENCODE exon, the entire span of other annotated genes on either strand and the unassigned table window. It combines exclusion intervals on X and Y. The main analysis also removes 150 bases on either side of each exclusion. We checked zero and 500 bases. [intervals.csv](intervals.csv) lists all retained intervals. We split the initial interval at its midpoint before summing usable bases in each half.
- The 129 letters occupy 2,584,025 to 2,584,154. The adjacent 169 letters occupy 2,583,856 to 2,584,025. The final section uses 2,566,028 to 2,567,292 as in E055. The two atlas models differ there by two bases. We checked the stored coverage for A and the final section against E055. Some first-section bases also overlap the body of an opposite-strand gene. We cannot identify the strand of coverage in the original tracks.
- We multiply the depth of each interval by its overlap in bases. We sum results on X and Y by group and stage. The same sequence occurs on both chromosomes. Coverage counts aligned bases, not individual RNA molecules. For each group we divide a region by the total aligned bases or the local intron sum. We divide the second stage ratio by the first stage ratio. Length cancels for each fixed interval. We omit ratios with a zero denominator or initial numerator. A final zero is valid. We add no counts.
- We require at least 500 aligned bases in the local intron at each stage. We check zero and 1,000 as alternatives. All groups passed the main rule. We report the median of group changes. In [changes.csv](changes.csv), the range after leaving out each group is a sensitivity check. The intervals, the number of observations and all medians are descriptive. There is no claim of statistical significance. The analysis cannot identify a causal mechanism.

## Check joins and library composition

[controls.py](controls.py) reuses the same RNA libraries, the earlier [Snaptron screen](../neural/screen.py) and [recount3](https://rna.recount.bio/) quality records. The screen counts reverse-strand joins on X only. For the shared acceptor it reports the join associated with A as `marker`, the alternative join as `alt` and all joins as `joins`. These are the intervals from 2,567,293 to 2,583,843 and 2,609,105 in the one-based Snaptron format. Y joins are not part of that screen. Different mapping across X and Y can affect ratios of joins to coverage. The marker can occur without the whole sequence. The `after` field is coverage of the next 169 letters in the first section.

For join comparisons we required at least five observations of that specific join class per stage. We repeated the calculation with a minimum of one. The threshold applies to the selected join class. Earlier analyses sometimes used a threshold on all incoming joins. The sets can differ.

The [library totals](library.csv) include `intron_sum` and `junction_coverage` from recount3. We checked that the reported intron percentages agreed with intron sums divided by all aligned bases. The quality table covers the full library. A change can reflect biological or technical differences. The library measures do not match the local region for abundance, length, sequence or processing speed.

In [controls.csv](controls.csv), all changes are ratios between stages calculated within the same group. The labels mean the following.

- `per_total` divides the measurement by total aligned bases.
- `per_local` divides the measurement by the local masked intron sum.
- `per_introns` divides the local intron sum by the intron sum across the library.
- `per_global` divides the local join count by library junction coverage.
- `relative` divides the local fraction of junction coverage by the local fraction of intron coverage. This is an additional sensitivity check. This value is not an estimate of RNA lifetime.

## Commands

Run from this directory. Keep downloaded files outside Git. The first check requires only the saved results.

```sh
python3 check.py
work=$(mktemp -d)
python3 fetch.py "$work"
python3 rates.py "$work"
curl -fsSL https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_47/gencode.v47.annotation.gtf.gz -o "$work/v47.gtf.gz"
```

First follow [Human coverage and side analyses](../../docs/REPRODUCE.md#human-coverage-and-side-analyses) through `python3 coverage.py`. A previous cache with `screen.tsv`, `coverage_runs.csv` and the `coverage/` directory is sufficient. The old analysis uses pyBigWig with remote access. The code checks the SHA-256 digest for GENCODE 47 against the earlier E026 reference. The controls script also runs the split calculation.

```sh
python3 controls.py ../neural "$work/v47.gtf.gz" "$work"
python3 check.py
git diff -- '*.csv'
```

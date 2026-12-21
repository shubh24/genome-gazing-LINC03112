# Reproduce the reporter comparison

Run these commands in this directory with Python 3.11 or later and curl. The Python code uses the standard library. The downloads are public supplements. Keep them outside Git. The [plan](PLAN.md) records what we knew before the comparison.

```sh
set -e
w=$(mktemp -d)
curl -fsSL https://pmc-oa-opendata.s3.amazonaws.com/PMC4299517.1/msb0010-0748-SD3.txt -o "$w/msb0010-0748-SD3.txt"
curl -fsSL https://pmc-oa-opendata.s3.amazonaws.com/PMC4299517.1/msb0010-0748-SD8.xlsx -o "$w/msb0010-0748-SD8.xlsx"
curl -fsSL https://pmc-oa-opendata.s3.amazonaws.com/PMC5778536.1/gkx1114_supp.zip -o "$w/gkx1114_supp.zip"
python3 compare.py "$w"
python3 secondary.py "$w"
python3 check.py
```

Only the last command is needed for an offline check of the saved tables.

## Sequence positions

[compare.py](compare.py) uses [the same sequence sources as E002](../evolution/report.md). Its inputs include the [UCSC 100-way alignment](../evolution/region.maf) on GRCh38 and the [saved Ensembl alignment](../../extended.json). It reverses and complements the UCSC DNA strands together. The Ensembl sequences already run in the direction of human A. It finds the 129 letters of human A in the human reference row. It counts aligned letters in the other species, excluding gaps, to find the actual positions of A and of the aligned start 106 human bases earlier.

For each sequence we checked the reference A letters, the distance between starts and the ATG against [frames.csv](../evolution/frames.csv). The two human rows also match an independent extraction from the reverse strand of GRCh38 chromosome X. We used positions 2,583,844 through 2,584,611 of transcript PB.107472.768 in [the RNA atlas](../longreads/locus.gtf). A begins at 2,584,154 and B at 2,584,260. Both are in the same exon. An exon is a section retained in the RNA. This verifies the reading direction in the model. It does not show which animal transcripts contain both starts.

We collapse two human rows into one. No species enters this panel if E002 lacked a usable aligned triplet. The first base of A is zero for the stop coordinate in [pairs.csv](pairs.csv). The position of the human B stop is +113 on that scale. We identified earlier ATG letters inside the six bases before each site after reading the study exclusions. The result with the dog omitted is a sensitivity check.

## Scores and controls

[scores.py](scores.py) checks each SHA-256 digest before use. It changes U to T for lookup. The source is Noderer et al., [Molecular Systems Biology, 2014](https://doi.org/10.15252/msb.20145136), PMC4299517.1. The reporter measurements used PD-31 mouse pre-B cells. The authors fitted the relative signal from two fluorescent proteins using a statistical model that accounts for pairs of letters. Table S2 gives the estimates and 95% intervals. Those intervals concern the model. They do not include the effects of different species or cells.

- [Table S2](https://pmc-oa-opendata.s3.amazonaws.com/PMC4299517.1/msb0010-0748-SD3.txt) is SD3. We verified all 65,536 unique 11-letter sequences, fixed central AUG and bounds. Scores range from 12 to 150. For each score we count all smaller values plus half the ties. We divide by 65,536 and multiply by 100. The result is the percentile in [contexts.csv](contexts.csv).
- [Figure 4 source data](https://pmc-oa-opendata.s3.amazonaws.com/PMC4299517.1/msb0010-0748-SD8.xlsx) are SD8. Column A gives the sequence. We multiplied the measurements in column B and model results in column E by 100. The squared Pearson correlation between B and E is 0.833 for all 79 rows. Using Table S2 for the same rows gives 0.831. The median absolute difference between the Figure 4 measurements and Table S2 scores is seven units. This checks the source and the ranking. It is not a validation in neurons.
- The reference context GCCACCAUGGG has an individual value of 100 in Figure 4 after scaling. Its Figure 4 model value is 89 and its Table S2 model value is 83. The model columns in these two files are closely correlated but differ by a median of six units. We use Table S2 unchanged throughout. We do not interpret its values as percentages of the individual reference.
- [groups.csv](groups.csv) groups each source separately by A or G at −3 and G at +4. The published model excludes contexts containing an earlier AUG from its fitting step. It provides estimates for those sequences. Treat them as extrapolations. The model ranges and percentiles include all rows.
- [secondary.py](secondary.py) reads only the text table in the [supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC5778536.1/gkx1114_supp.zip) of Diaz de Arce et al., [Nucleic Acids Research](https://doi.org/10.1093/nar/gkx1114), PMC5778536.1. We verified the 8-letter sequences and counted the central triplets at offsets 4 through 6. All nine triplets differ from AUG. This is a data availability check.

For an additional 17-letter sequence from −10 through +7 in reading order, use `scores.table(directory)[sequence[4:15]]` in Python. The sequence must have an intact ATG at offset 10. The returned fields are the score, lower bound, upper bound and percentile. An absent start has no score. Do not convert a missing start to zero.

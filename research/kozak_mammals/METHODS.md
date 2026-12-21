# Methods for the sequence comparison

Read the [test plan](PLAN.md) and [results](README.md). The unit is one named species. There are no human subjects, donors or new RNA measurements in this test.

## Sources and coverage

We retrieved the new data on 20 December 2026 local time, 21 December UTC. The [input list](sources.csv) records the URLs and SHA-256 checksums. For UCSC API tracks, the checksum covers the track array only. We used JSON with sorted keys and no extra spaces. This omits retrieval times. Other input checksums cover the bytes of each file.

| Alignment | Rows considered | Rows with intact A and A context | Species retained after combining |
|---|---:|---:|---:|
| [UCSC hg38 Cactus 447](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/cactus447way/README.txt) | 447 | 177 | 173 |
| [UCSC hg38 Multiz 100](../evolution/region.maf) | 21 | 9 | 5 |
| [Ensembl EPO](../../extended.json) | 20 | 7 | 3 |
| [Hiller Lab Multiz 470](https://genome.ucsc.edu/cgi-bin/hgTrackUi?db=hg38&g=cons470way) | 470 | 202 | 153 |

The Cactus and Hiller Lab tracks extend the earlier comparison. The other two files come from [E002](../evolution/report.md). Multiz 100 includes the mammals represented in the local file. EPO excludes the repeated human Y row. A row in a track can have no aligned data at this position. The two new tracks cover the full lists of assemblies. We did not assume that their species were separate samples.

We used hg38 chromosome X from 2,583,950 to 2,584,420 in the UCSC API. These API coordinates start at zero and exclude the last coordinate. [Cactus 447](https://api.genome.ucsc.edu/getData/track?genome=hg38;track=cactus447way;chrom=chrX;start=2583950;end=2584420) uses the corrected 2026 track. We checked the reported lengths against the ungapped strings. We read the [470 alignment](https://api.genome.ucsc.edu/getData/track?genome=hg38;track=multiz470way;chrom=chrX;start=2583950;end=2584420) with the same coordinate checks.

For Cactus, we used the scientific names and assembly trees. For Multiz 470, we used [UCSC track metadata](https://github.com/ucscGenomeBrowser/kent/blob/master/src/hg/makeDb/trackDb/human/hg38/cons470way.html). The DNA Zoo lookup in panels.py supplies assembly tags omitted from that table. We checked those tags against the [UCSC track list](https://api.genome.ucsc.edu/list/tracks?genome=hg38). We merged [Callithrix pygmaea and Cebuella pygmaea](https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id=9493). We grouped Cebus capucinus imitator with Cebus imitator. We used Microcebus jonahi for [VSMF01126507.1](https://www.ncbi.nlm.nih.gov/nuccore/VSMF01126507.1). Other names use the first two parts of the source label. Taxonomic revisions can change these groupings.

When multiple rows passed the A criteria, we kept the first source in the table above. Within a source we sorted assembly tags alphabetically. We made this choice to retain the broad primate alignment and earlier measurements. We retained that choice when the selected record lacked B. We did not choose between assemblies on the basis of the B results. [All retained assembly rows](assemblies.csv) have the original values before any extra sequence checks.

## Measurements

1. Human A spans hg38 chrX 2,584,026 through 2,584,154 on the reverse strand. These coordinates start at one and include both ends. Alignments use the human row to locate A. Reverse the strand as necessary to read in the RNA direction. We require the entire 129-base A interval, ATG at the first triplet and the first in-frame stop at offset 126. We require ten known bases before A. We also check that the human sequence agrees with the local reference.
2. Use one continuous chromosome or scaffold and strand. In the 470 track we preserve a reported positive gap of up to 1,000 bases on that same scaffold as unknown bases. These represent unobserved letters. We do not fill a gap from a different species. Gaps in the A sequence fail the intact A test. A scaffold change or a reversal ends the interval. See [coverage and exclusion reasons](coverage.csv).
3. Locate the three aligned human B bases. Require three consecutive, unambiguous bases in the other genome. Measure the actual number of bases between starts. Test the triplet exactly 106 bases before A as a separate comparison. Record other observed ATGs in the 129 preceding bases. An incomplete region can hide a nearby ATG.
4. For each complete window, take 10 bases before the first ATG base and 7 starting there. Use −3 and +4 for the four context classes in [summary.csv](summary.csv). A missing window and a known triplet other than ATG are separate categories. An ATG call requires the exact triplet. A different triplet could still support noncanonical initiation.
5. For an aligned ATG, advance three bases at a time from B. Record the first TAA, TAG or TGA with all three letters in the measured span. Stop the search if a base is unknown. Do not read past the end of A. In [strict.csv](strict.csv), a blank stop means no complete stop through A. Outside that table the stop can also be unknown or inapplicable.

## Extra checks after the alignment test

The 470 alignment omits letters between the two starts in many records. We first examined examples with TGA. We then attempted all 470 records chosen for the species table with a usable genome identifier. A further check targeted the shorter windows in three Rousettus bats. [Intervals](intervals.csv) lists the source, returned version, check result and SHA-256 of the uppercase sequence in the reading direction.

We requested 258 bases. The interval includes all 129 bases before A and A itself. A sequence passes if all 258 bases are known and all observed alignment letters in that span match. We do not infer a new aligned B triplet when its alignment was missing. Instead, a verified interval can complete the context, the intervening sequence and the separate test at fixed spacing.

- 117 intervals passed. We had no usable short sequence accession for 28 records. Seven returned intervals had missing letters or incomplete length. One platypus interval disagreed with the alignment. The original assembly rows remain available for all failures. We did not use a failed interval to supply any bases.
- UCSC queries failed for eulMac1, lipVex1 and cebCap1. The first two returned incomplete sequences from NCBI. We grouped cebCap1 with the earlier capuchin row. The newer sea lion chromosome CM019819.2 disagreed. The original version CM019819.1 matched.
- The [Egyptian rousette assembly report](https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/014/176/215/GCF_014176215.1_mRouAeg1.p/GCF_014176215.1_mRouAeg1.p_assembly_report.txt) connects scaffold_m13_p_19 to JACASE010000019.1. The second sequence was BNJM01000071.1. They have identical 258-base intervals. We did not recover the nine missing letters from the Madagascar rousette DNA Zoo scaffold.
- We excluded the Cactus 241 browser track because it had multiple alignments per species. The Cactus 447 chrY check had only the human row. We excluded it. These extra checks do not supply independent biological samples.

## Reading the columns

- A_site gives the one-based first base of A on the source scaffold. A_strand gives its reading direction. A_sha256 covers the 129 bases in that direction.
- B_distance gives the positive distance upstream. B_aligned_triplet follows the alignment. B_fixed_triplet uses the exact human distance. The contexts and classes correspond to these separate tests.
- A_codon38 starts at A offset 111. overlap113 begins at offset 113. It is in the predicted B frame at spacing 106. B_stop gives the first stop offset relative to A. Negative values precede A.
- nearby_ATGs lists observed starts as negative offsets. upstream_bases gives the available span. unknown_upstream counts unknown letters in the final 129 preceding positions. Require a span of at least 129 with zero unknowns for an exhaustive search.
- original_unknown_B_interval and unknown_B_interval give the number of unknown letters between starts before and after verification. A blank means no aligned triplet. interval_verified equals 1 only for a successful extra sequence check. A zero can also mean the original alignment was already complete.
- [species.csv](species.csv) retains all 334 species. [strict.csv](strict.csv) requires aligned ATG, two complete contexts and no intervening unknowns. Sequence conservation cannot prove an intact mature RNA or active translation.

## Reproduction

Use Python 3.10 or later and curl. We used Python 3.13.5 and the standard library. Run these commands from this directory. The offline check only reads the saved tables and repository inputs.

```sh
python3 check.py
```

The full calculation downloads small public windows to temporary storage and replaces the CSV tables in this directory. The first pass prepares the species list. The last pass incorporates the additional windows. Compare the new checksums to the saved records if a public resource changes.

```sh
work=$(mktemp -d)
python3 fetch.py "$work"
python3 panels.py "$work"
python3 windows.py "$work"
python3 panels.py "$work"
python3 check.py
```

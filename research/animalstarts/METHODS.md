# Methods and reproduction

The data were checked on 20 December 2026. The [plan](PLAN.md) records the initial questions and the secondary checks. All comparisons are exploratory. No difference in sample counts is a statistical test. We did not change earlier results.

## Commands

Start in `research/animalstarts`. Use Python 3.13, curl and pyBigWig 0.3.30 with remote support for the fish tracks. Use the same shell for these commands. The [offline check](check.py) needs only Python and the files in Git.

```sh
python3 check.py
export WORK=$(mktemp -d)
python3 -c 'import pyBigWig; assert pyBigWig.remote'
python3 dna.py
python3 transcript.py
python3 fish_fetch.py
python3 fish.py
```

We reused existing intermediate files for the two rodent analyses. To use a local cache, pass its absolute paths to `rat.py` and `mouse.py` below. The [optional restoration](restore.py) downloads the original public data again if necessary. It needs a C compiler, zlib, vdb-dump, the [earlier dependencies](../public_methods/README.md) and adequate disk space. The six short-read mouse archives total about 16 GB. The five long-read archives total about 10 GB. Restoration processes one archive at a time and removes its downloaded copy after processing. It uses separate new folders under WORK. We did not repeat these large downloads for this review.

```sh
python3 restore.py rat
python3 rat.py "$WORK/rat/research/analysis"
python3 restore.py mouse_short
python3 restore.py mouse_long
python3 mouse.py "$WORK/mouse_short/research/analysis" "$WORK/mouse_long/research/analysis"
python3 check.py
git diff -- '*.csv'
```

## 1. DNA and model checks

[dna.py](dna.py) uses both strands of the [listed intervals](intervals.csv). These coordinates start at zero and exclude the end. The reference sequences come from the UCSC sequence API, the local [mouse interval](../mouse/window.txt) and the [human locus](../../rna-pairs/locus.json). Sequence results in [sequences.csv](sequences.csv) use inclusive one-based coordinates. For the human reverse strand, the higher coordinate is the first RNA letter.

- We used the [mouse chromosome 7 interval from E021](../mouse/report.md), the rat chromosome 20 sequence from [E008](../pause/report.md) and chicken chromosome 1 from [E039](../animalcheck/README.md). A separate check near the rat Dhrsx annotation on chromosome 12 gave no candidate. The original rat test used the chromosome 20 locus. We make no assumption that chromosome 12 also contains A.
- For fish, the old alignment used danRer10 chromosome 9. We searched GRCz11 chromosome 9 near the corresponding end and chromosome 1 near the [dhrsx annotation](https://hgdownload.soe.ucsc.edu/goldenPath/danRer11/database/ncbiRefSeq.txt.gz). We used two adjacent windows on chromosome 9. Neither recovered copy touches a window edge. We inspected both strands for ATG, 42 predicted amino acids and a stop. A maximum of ten amino acid differences retained all previously studied candidates. The earlier exploratory threshold of five missed rat, which differs at six positions. The lower initial chromosome 9 interval also missed the fish copy. This is a search for known regions. It cannot count every copy in the genome.
- We read the triplets at positions −106 and +113 relative to the A start. We list each earlier ATG and its first stop in that grouping of three. The first set covers 129 bases before A. The second uses 457 bases before A, the length in the longest [human model](../synthesis/starts.csv). This is continuous DNA. Removed intervals, upstream RNA joins and nonstandard starts could change the predictions.
- We used RefSeq as served by UCSC. [Hashes](refsha.csv) identify the compressed tables. The [model list](models.csv) includes positive-strand exons overlapping A and same-chromosome *dhrsx* models. The chicken molecular evidence comes from a separate archive search. Absence from a model is not evidence of absence from cells. In GRCz11 we counted exact 15-, 21- and 30-letter windows in chromosome 1 A that also occur on either strand of chromosome 9 A. The [matching counts](fish_words.csv) test only these copies.

## 2. Public RNA clones

[transcript.py](transcript.py) queries the UCSC all_mrna and all_est tables in the exact rat, chicken and zebrafish A intervals. An EST is a short sequence from a copy of an RNA. Five of 13 returned alignments cross the region without an aligned block in A. We excluded those five. We fetched [NCBI GenBank](https://www.ncbi.nlm.nih.gov/nuccore/BX950546.2) records for all eight remaining accessions. We checked the orientation, recorded length, clone label and exact match to the species reference. The [clone table](clones.csv) gives the first matched base in the sequence oriented like A. A reverse alignment alone does not establish that the original RNA was on the A strand. The tissue and age statements come from the GenBank records. Technical duplicates share a clone label. We used all records, with no selection by tissue.

For chicken BX950546.2 we compared the last six block starts with the downstream exon starts of XM_015277734.2. The first five ends also match. The final block ends within the final exon. The archive record describes the source as brain with cerebrum and cerebellum excluded. This observation does not establish an independent RNA start or translation.

## 3. Zebrafish coverage and RNA start sites

[fish_fetch.py](fish_fetch.py) uses the [DANIO-CODE index](https://trackhub2.genereg.net/DANIO-CODE/danRer11/trackDb.txt). Its SHA-256 was `ec0e639c4ce8a85471ad4c3a4654c2fc035c0432d033d83014f8ef647fce0270`. We used the tracks named by that index on danRer11. [Hashes](fish_files.csv) cover the full cluster files or the selected intervals in compact JSON. Remote retrieval can change if the public hub changes.

- [PRJEB12982](https://www.ncbi.nlm.nih.gov/bioproject/PRJEB12982) supplied 88 positive and 88 matching negative strand tracks at 18 stages. These are the DANIO-CODE tracks available for the study. A track is a sample measurement. It does not represent one fish. Adult brain labels came from GSE61108 (16), GSE62221 (1), GSE66362 (13) and SRP044781 (1). We included all 31 such unstranded tracks. The sample rows also show three unstranded embryonic RNA tracks in SRA055273. Only the Prim-5 track had coverage of chromosome 1 A, over 114 bases. None covered chromosome 9 A.
- [fish.py](fish.py) counts positions with any nonzero signal over each region. It also stores the mean absolute track signal across all bases, including uncovered bases. These are source track units. We do not interpret them as molecules. The shared 129-base control starts at 33,468,185 on chromosome 1. All three models have that exon. The chromosome 9 downstream control starts at 55,705,073. Both coordinates use zero-based positions. We also tested the preceding 129 bases and the start of the shorter *dhrsx* model. The stage groups and the 100-base checks were chosen after inspection. We excluded no PRJEB12982 tracks. The [table for each stage](fish_stage.csv) preserves the individual study and strand.
- [SRA055273](https://genome.cshlp.org/content/23/11/1938) supplied 16 CAGE profiles with matching cluster tables. These include an unfertilised egg. The source category for that sample lists an adult age. We label it as egg. Our start windows include all model first bases within each of three groups plus 100 bases on either side. The start coordinates from [models.csv](models.csv) are one-based. For chromosome 1 the long models start at 33,383,673 and 33,383,674. The shorter model starts at 33,401,774. Chromosome 9 has two predicted starts at 55,648,886 and 55,649,013. We counted positive-strand cluster overlaps and, separately, positions with nonzero signal in the single profile for each sample. The signal is not a direct count of molecules. An initial inspection of the broader 1,500-base neighbourhood also found no positive-strand clusters around either A interval. We did not use polyadenylation clusters to identify RNA starts.

## 4. Mouse ends and rat reading frames

[mouse.py](mouse.py) uses the same samples and cached files as E021 and E022. We verified the original 30-letter counts in six [GSE96107](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96107) libraries. We then required the first 21 letters of A and 0, 3, 4, 10 or 20 preceding letters on one read. Each pair counts once per rule. Short fragments and sequencing errors can fail the longer tests. We also oriented the six [SRP321063](https://pmc.ncbi.nlm.nih.gov/articles/PMC8891264/) reads from E022 that covered all of A and both joins. We counted consecutive G letters before the first 12 letters of A. We compared these bases to chromosome 7. We checked the observed repeated motif GTATCAAC near the end after inspection. This library used amplified cDNA. The motif is a diagnostic clue. It cannot establish an exact biological start. The two mouse studies sampled different cells. We cannot compare percentages across them.

[rat.py](rat.py) uses the same partial data as E008 from SRP211959 and SRP264878. The [source files and hashes](../public_methods/inputs.json) identify the compressed prefixes. We applied the [earlier tag and offset filters](../pause/calibration.csv). The offset estimates where the ribosome holds the growing chain. We subtract the matched read index from the matched reference index and add the accepted offset. The remainder after division by three gives the grouping relative to A. We count each distinct read and position once. The table also shows raw counts.

The controls use category 2 of the first 15,000 control records per run or all if fewer. These cover known coding ends, separate from the category 1 coding starts used for calibration. The longest local control file was truncated beyond that limit. We used the same limit as the start calibration in all files. We retained estimated positions 9–27 bases before a known stop. The largest file gives 1,023 of 1,796 control observations in the expected frame. We checked the target over codons 2–34, 2–27 and 2–42. The first interval omits the disputed peak at codon 35. The second is before the rat RefSeq models start. These are sparse estimates from previously used file prefixes. They cannot establish the translation start or a finished protein.

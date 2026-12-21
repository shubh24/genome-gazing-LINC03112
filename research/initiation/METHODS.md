# Reproduce the human neuron test

## Inputs and design

Read the [plan](PLAN.md) first. This is an exploratory, targeted search. [GSE180240](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE180240), [SRP328685](https://www.ebi.ac.uk/ena/browser/view/SRP328685) and PRJNA747247 identify the same human study. [E006](../../experiments/E006.md) indexed its runs. [E007](../../experiments/E007.md) sampled two zero-hour files. [E057](../../experiments/E057.md) checked summary tables. This test uses the other six-hour samples with harringtonine and solvent. These data cannot compare developmental stages. We use a different mapping and scoring method from the [publication](https://pmc.ncbi.nlm.nih.gov/articles/PMC10198132/).

The source tables give 12 runs, six for ribosome profiling and six for RNA. The [ribosome manifest](files.csv) and [RNA counts](rna.csv) include the SRA size, MD5 and SHA-256 of the local extracted matches. Each run must have the expected number of reads. The ribosome reads have 50 bases each. RNA read lengths can vary. We checked all base totals. An ENA download could not connect. The complete AWS archives supplied the data. We kept no partial scans in the counts. The AWS downloader stores temporary chunks before assembly and verifies each archive against NCBI. The analysis used about 22.5 GB for the 12 SRA files.

## Commands

Use Python 3.13, C++17, curl and NCBI vdb-dump 3.4.1. We used a little-endian Mac. Start in this directory on a machine with at least 35 GB free. These commands write local results and large temporary files. Keep the temporary directory outside the repository.

```sh
set -e
w=$(mktemp -d)
vdb=$(command -v vdb-dump)
curl -fsSL 'https://www.ebi.ac.uk/ena/portal/api/filereport?accession=SRP328685&result=read_run&fields=run_accession,sample_alias,sample_title,library_layout,read_count,base_count,fastq_ftp,fastq_md5,fastq_bytes&format=tsv' -o "$w/ena.tsv"
curl -fsSL https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr19.fa.gz -o "$w/chr19.fa.gz"
curl -fsSL https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/refGene.txt.gz -o "$w/refGene.txt.gz"
curl -fsSL https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.2bit -o "$w/hg38.2bit"
python3 refs.py "$w" "$w/chr19.fa.gz" "$w/refGene.txt.gz"
c++ -O3 -std=c++17 locations.cpp -o "$w/locations"
c++ -O3 -std=c++17 screen.cpp -o "$w/screen"
c++ -O3 -std=c++17 rna.cpp -o "$w/rna"
"$w/locations" "$w/refs.tsv" "$w/hg38.2bit" > "$w/locations.tsv"
python3 recovery.py "$w"
python3 fetch.py "$w"
python3 run.py "$w" "$vdb"
python3 inspect_controls.py "$w"
python3 analyse.py "$w"
python3 aggregate.py
python3 sensitivity.py
python3 fetch_rna.py "$w"
python3 rna.py "$w" "$vdb"
python3 check.py
(cd audit && python3 test_ends.py "$w" && python3 check.py)
```

The [separate check](audit/README.md) describes its assumptions. The source MD5 for hg38.2bit was `dcc3ea27079aa6dc3f9deccd7275e0f8` in our download. The SHA-256 values of the compressed chromosome and refGene inputs from the earlier frame analysis were `e56423c5fb8d06fd34f6c9ddd7b7cb40aa97cd73c8f3e5b6a3a41ea4556cd4e8` and `58fbc18d60bcda5fd4635e71b99dffde09d6eb67995c7f9ded3af194eb789756`. The UCSC tables can change.

## Mapping and controls

1. [refs.py](refs.py) uses the GRCh38 reverse strand at X 2,583,844 through 2,584,611. Both ends are included. We call the first base of A zero. The B start is at −106. The earlier possible start is at −339. We selected one complete RefSeq coding region per chromosome 19 gene. We required the standard start, an in-frame stop, at least 42 preceding bases and at least 225 coding bases. We chose the longest eligible coding region. The control sequence extends from 42 bases before the start through the first 225 coding bases.
2. [screen.cpp](screen.cpp) searches each read for an exact 21-base segment on either strand of the target. It checks starting offsets 0 through 10. It checks offset 3 for the coding controls. [locations.cpp](locations.cpp) counts both orientations of these segments across 455 sequences in UCSC hg38.2bit. It skips gaps with unknown bases. A qualifying segment must occur only once in the reference panel. A target segment must map inside the X or Y interval with no other exact occurrence. One or two matching sex chromosome locations count as one region. Control segments must have exactly one genomic hit outside that interval. This excludes some fragments at exon boundaries. It does not check every possible splice junction or nonreference allele. See [anchor counts](anchors.csv).
3. [helpers.py](helpers.py) removes three leading bases and requires the following 21 to match the RNA direction. It marks the first eight consecutive A bases from raw offset 21 onward as the beginning of the added tail. The retained insert must match exactly. A terminal A can merge into the tail. The [code test](recovery.csv) checks all three starts, offsets 10 to 15 and lengths 24 to 35 in both orientations. Four additional negative sequences gave no hits.
4. [analyse.py](analyse.py) estimates the distance from the fragment beginning to a known start separately for each length and file. It uses the highest count 10 to 15 bases before the known start. Ties favor the distance closest to 12, then the smaller distance. For the [frame check](frames.csv), it counts the three possible groups of bases in the interior of control genes. It uses the dominant group and the closest compatible offset from 9 to 16 bases. See the [control counts](calibration.csv) and [matching positions](positions.csv). The main frame test uses A-relative positions 9 to 103. B has its first base at remainder 2 relative to A. Treatment changes the distribution of ribosomes. We use solvent samples for the main frame comparison.
5. [aggregate.py](aggregate.py) applies the planned thresholds to pooled counts and checks repeats. Nearby counts span 20 bases. The central window spans five. We divide the nearby count by four for the equal-width comparison. We compare treatment and solvent per total read in each group. If the control count is zero, we require a positive treated count in addition to the other conditions. No fold change is reported with a zero denominator. The anchor-only check uses a fixed distance of 12 without a tail filter. Its boundaries count left ends only. [sensitivity.py](sensitivity.py) counts pairs of ends within runs and compares each site with the total known start signal. Equal ends can represent different molecules. Distinct ends can also come from fragment processing.
6. [rna.cpp](rna.cpp) and [rna.py](rna.py) check either orientation of each RNA read for an exact 31-base match. The middle 21 bases must pass the same locus test. The A and B windows cover 129 bases each. B uses 64 bases on either side of its first base. The additional regions cover the 106 bases before A and the next 169 after it. Each read counts at most once per direction per region. We combined directions for the screening rate. The table gives each direction separately. We did not infer the source strand or complete transcript. The regions overlap. Do not sum their counts.

# E116 · Data, checks and limits

20 December 2026 · [Result](README.md) · [Plan and additions](PLAN.md) · [Second study plan](g11_plan.md)

## Reproduce

Work from `research/afishreading` in a clean copy. The full calculation writes new tables here. Use Python 3.13, uv, curl, a C99 compiler and the lz4 command. The run used Python 3.13.5 and the versions below. Use a new temporary folder. The original genome has 1.41 billion letters. The compressed genome file is 372 MB. The 48-hour conversion reads compressed files in blocks.

```sh
python3 check.py
w=$(mktemp -d)
uv venv --python 3.13 "$w/env"
uv pip install --python "$w/env/bin/python" numpy==2.5.5 pyBigWig==0.3.30 py2bit==1.0.2
py="$w/env/bin/python"
"$py" fetch.py "$w"
"$py" matched.py "$w"
"$py" tracks.py "$w"
"$py" terminal.py "$w"
"$py" orfs.py "$w"
"$py" g11_fetch.py "$w"
"$py" g11_tracks.py "$w" "$w"
"$py" g11_verify.py "$w" "$w"
"$py" second.py "$w"
python3 check.py
```

[Inputs and checksums](sources.csv) cover files from GEO, UCSC and Ensembl. Each JSON checksum covers only upper-case DNA. Live annotations can change. Compare the resulting tables with the saved copies. See also the [48-hour conversion](g11.md) and its [inputs](g11_sources.csv). The offline check uses only Python and the files in Git.

## Loci and possible starts

We used the [GRCz11 locations from E067](../animalstarts/sequences.csv). The first letter of A has offset zero. We use one-based positions in the [coordinate table](coordinates.csv) and zero-based, half-open coordinates inside the scripts. Offsets in the result tables include both endpoints. A covers +0 through +125, followed by the three-letter stop at +126 through +128. The two chromosome 1 [RNA models](../animalstarts/models.csv) start at −211 or −212. An ATG at −180 can specify an additional 60 amino acids before A. The ATG at −184 instead predicts a stop at −148. On chromosome 9, the ATG at −194 has the same grouping as +1, and can extend as far as the stop at +67. Neither fish genome site has the human B start at −106.

[Coordinates](coordinates.py) converts the GRCz11 sites to the older Zv9 genome using the UCSC alignment between assemblies. Each sequence falls in one continuous block on the same strand. For both sites the 457 earlier letters plus the 129 letters of A match the hashes from E067. All 623 letters at each site, including 37 later letters, agree between assemblies.

The [genome check](matched.py) uses the UCSC [2bit reader](twobit.py) written for this check. The py2bit library could read both target regions but failed when retrieving chromosome M. We verified the download against the UCSC MD5 file and checked the sequence lengths and both target regions independently. The [C program](unique.c) counts exact copies of 27-letter strings and all alternatives differing by one base. It checks both strands and excludes windows with an unknown letter. It cannot span gaps or splice junctions.

For the older study, the possible offsets from the footprint start to the P site range from 12 to 14. Therefore a footprint on any of the 126 letters can begin between −14 and +113. Each complete footprint has at least 27 letters. All [256 possible prefixes](words.csv) from the two regions are unique within one difference in [Zv9](genome.csv). This tests reference DNA. We did not obtain individual read sequences, uncertain base calls, alternative splice junctions, alignment scores or counts of molecular duplicates. We did not repeat the whole-genome check on GRCz11.

## Published tracks

- The [first study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE46512) has eight forward and eight reverse bigWig tracks. The [day 5 sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1131537) is one sample. The authors report offsets of 12 for lengths 27–28, 13 for 29–31 and 14 for 32. We used the supplied P-site positions directly. The raw day 5 FASTQ alone was listed at more than 4 GB. We used the compact tracks for this screen.
- For the second study, we compared the [processed 48-hour profiles](g11.md) with the [GSE53693 experiment](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE53693). All 93 run IDs in the lab's ribosome profile match the 48-hour RPF entries of [ENA SRP034750](https://www.ebi.ac.uk/ena/browser/view/SRP034750). The authors' plot shifts forward reads by 12 letters and reverse reads by −12. The RNA comparison has a separate source. Neither track supplies a series of independent biological replicates.
- To repeat the metadata check, download [the ENA run list](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=SRP034750&result=read_run&fields=run_accession%2Csample_title&format=tsv). Select titles that start with `48h RPFs` and compare the set of run accessions to the [sample table](g11_samples.csv). A run here can be part of a larger sequencing library.
- We read single positions at full resolution. An occupied site has nonzero signal. The total is the sum of absolute values over positions. Reverse tracks in GSE46512 use negative values. Signal units need not count distinct ribosomes. The 48-hour files can carry fractional weights. We did not compare magnitudes across samples. The sums in the bigWig headers can be rounded.

[Track headers](tracks.csv) · [Day 5 and earlier positions](observations.csv) · [Regional counts](windows.csv) · [48-hour headers](second_tracks.csv) · [48-hour positions](second_observations.csv) · [48-hour regions](second_windows.csv) · [48-hour RNA](second_rna.csv)

## Reading controls

[Analysis](tracks.py) and [48-hour comparison](second.py) use the same rule. We selected complete forward NM reference transcripts on numbered chromosomes. We required a coding length divisible by three. We used the first accession in alphabetical order per gene symbol. We excluded *dhrsx* and measured its main coding sequence separately. The RefSeq accession is NM_001256719 in Zv9 and NM_001256719.1 in GRCz11. Its coding region has 972 letters before its stop. [Older measurements](dhrsx.csv) and [48-hour measurements](second_dhrsx.csv) use spliced coding coordinates.

Use the first coding exon with at least 90 coding bases and omit 30 from each end. Specifically, skip a gene if its first coding exon is shorter. Ignore overlaps with earlier selected first coding intervals. Use even chromosomes for calibration and odd chromosomes for validation. For each set, count distinct positions and signal by distance from the start modulo three. Call an offset only if both sets contain at least 100 positions each and the same unique grouping receives at least half of the positions and half of the signal in each set. No GSE46512 stage passed both conditions. The GRCz11 data passed for offset zero.

The [primary screen](PLAN.md) also requires at least six different positions, signal in all three thirds in the expected grouping and a majority of sites and signal in this group. This is an exploratory rule. The interior excludes the first two and final two codons. We also shifted each position by one letter in either direction. The shift tables show the sequence screen alone. Its primary interpretation also requires successful calibration.

[First calibration](calibration.csv) · [Second calibration](second_calibration.csv) · [First shifts](shift.csv) · [Second shifts](second_shift.csv) · [Control starts](starts.csv) · [First ends](ends.csv) · [Second ends](second_ends.csv)

## Secondary check of the last codon

First we counted signals from −33 to +6 relative to the first stop letter. We kept final coding exons with at least 45 coding letters and omitted overlapping end windows. We then selected the pair at −3 and −2 **after** looking at these profiles and A. The two estimates are one letter apart and could both reflect the same codon.

For the [individual comparisons](terminal.py) we used the same reference selection and required an uninterrupted final coding segment of at least 255 bases, including the stop. We excluded overlapping pairs and required a standard stop. Each pair has one window at −126 through −1, and another at −252 through −127. Count positive positions at −3 and −2 for the first and −129 and −128 for the other. The stricter test requires both signals, with their sum at least half of the signal in that window. The paired summaries require both windows to meet the stated limits. The individual summaries apply the limits separately. The matched filters were chosen after we saw the five positions and 29 units. They cannot provide a calibrated false positive rate.

[Window pairs](end_pairs.csv) · [Counts by stop and depth](end_groups.csv) · [Total signal comparison](end_amount.csv)

## Did the second study's table include A?

[Table check](orfs.py) matches transcript IDs to exon coordinates on the same strand. All 53,094 Ensembl IDs in the published table match the Ensembl 73 file. Only one model overlaps A. Its first exon starts at +86 and covers the last 43 letters on chromosome 1. It lacks the start of A. The table reports a signal of 47 at 48 hours in that model's main *dhrsx* coding region. Other models can reuse these reads. Do not sum them or equate their counts with the newer GRCz11 processing.

The other two transcript sources have incomplete matches. The GEO file supplied 852 of 1,115 Schier IDs and none of the 565 Bartel IDs. We cannot exclude an untested transcript. A zero in the covered column counts only the matched models. We therefore checked the genomic tracks separately.

[Transcript coverage](models.csv) · [Partial match](partial.csv) · [Published coding rows](published.csv)

# E125 methods and source record

The [plan](PLAN.md) followed earlier work on the same data. The study review and calculations are exploratory. We did not add a new animal or sequence file.

## Which site did the source study estimate?

- The [Glock methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC8639352/) describe rat rn6 alignments, filtering of secondary matches and duplicate removal with a molecular tag. The authors used footprints of 24 to 34 letters. Their periodicity analysis estimated a P-site offset for each length. See the sections on alignment and three-nucleotide periodicity.
- We checked the [ribotools v1.0 archive](https://zenodo.org/records/3579508), file `schumanlab/ribotools-v1.0.zip`, MD5 `2ca75cfd319046db13955db2cc06d696`. In [main_periodicity.cpp](https://github.com/schumanlab/ribotools/blob/v1.0/main_periodicity.cpp#L66-L169), the code projects alignments back toward annotated starts. It chooses 12, 13 or 11 letters by the strongest frame for each length. It adds this number to the aligned start to estimate the P site. With three leading letters removed, these distances correspond to raw offsets of 15, 16 and 14. The code alone cannot tell us which distance applied to a particular run.
- The [Biever supplement, pages 36–37](https://fileserver-az.core.ac.uk/download/pdf/387901673.pdf#page=37) also describes P-site calibration by footprint length. [SRP211959](https://www.ebi.ac.uk/ena/browser/view/SRP211959) contains adult hippocampal monosome samples. [SRP264878](https://www.ebi.ac.uk/ena/browser/view/SRP264878) contains the Glock cultured neurons. We used the two Biever runs for which target and control records were available. We show all six Glock runs labelled `Hippocampal_Neurons_control_0s`. We cannot identify the exact subset used for Fig. 2a from the text.
- [Conjecture 25](https://conjectures.claude.com/genome-gazing/25) attributes the 217 footprints to reference 6. It lists both studies as inputs. It describes its own exact sequence search and frame counts on untreated cultures. The methods text we checked gives no per-run offsets. A P-site label is plausible. An A-site label cannot be excluded.
- As a further arithmetic check, 87% of 217 permits 188 or 189 in-frame reads after rounding. After removing 86 reads, 79% of 131 permits 103 or 104 in frame. This implies 84 to 86 in-frame reads removed, assuming unweighted counts and rounding to the nearest percent. If all 86 at one coordinate share a frame, all 86 must then be in frame. Moving a label by three letters keeps the same frame. This check cannot determine the site.
- [Repository history](https://github.com/shubh24/genome-gazing-LINC03112/commit/37261bfa0a0de3f7958e4e5a30b881895beed542) already distinguishes these studies. [E008](../pause/report.md) estimated P by length for the partial files. Its original complete file table lacked individual tags. It therefore tried fixed raw offsets of 14, 15 and 16. Those gave peaks at codons 35, 30 and 31. [E122](../arattarget/README.md) restored the tags and recalibrated the complete file. This analysis uses those same reads.

## Sequence and read selection

We used [UCSC rn7](https://api.genome.ucsc.edu/getData/sequence?genome=rn7;chrom=chr20;start=54422979;end=54423625), plus strand, chr20 positions 54,423,437 through 54,423,565 inclusive, one-based. [reference.csv](reference.csv) uses the standard genetic code. We verified all triplets against [E122](../arattarget/codons.csv) and the translation against [E072](../animalstarts/sequences.csv). With codons masked during matching, E122 found 46 different full reads for aspartate at 35 and 42 for alanine at 36. A fragment can cover a codon while the P site is elsewhere.

[extract.py](extract.py) reuses the [E008 inputs](../public_methods/inputs.json) and [E122 inputs](../arattarget/sources.csv). [extracts.csv](extracts.csv) records checksums of the used intermediate lines. The partial SRR9596299 target rows match the first 73 of 124 complete-file hits. Its first 15,000 control records match those from the new scan. The old local copy ends with a truncated control after 42,165 complete control records. This is beyond the part used. The new scan supplies the full controls.

[events.csv](events.csv) contains numeric groups within a run. A row is a candidate read. Each nonempty selection field gives its raw start relative to the proposed ATG at +0. The record number starts at 1. We split SRR9596299 after record 19,666,465. Its two parts are not independent replicates.

- `legacy` retains an exact stretch of at least 21 letters from E008. The raw start is the reference match start minus the match start in the read.
- We took the first ATCGTA at or after index 27. Its zero-based index is t. The estimated RNA insert occupies indices 3 through t−6 inclusive. Length equals t−8. The [end checks](../arattarget/ends.csv) support that estimate in SRR9596299. Tags and trimming are imperfect. Other runs use the same assumption.
- `exact` requires a unique exact placement of this whole insert in the local reference. `one_mm` permits one mismatch and requires a single placement. Both require at least 21 letters overlapping the recipe, an ACGT insert and no gaps. For the complete file, the [E122 screen](../arattarget/candidate.c) supplied additional candidates. For the other prefixes we could only recheck legacy hits. These local matches do not prove that a read has only one origin in the genome.

## Position estimates and controls

[analyze.py](analyze.py) adds a calibrated raw offset to each raw start. A position p in the window +78 through +122 belongs to codon floor(p / 3) + 1. A remainder of zero puts the estimate on the first letter. The corresponding A-site estimate is p + 3. [counts.csv](counts.csv) gives counts across all three letters, first letters alone and individual positions. It lists all ties. [profile.csv](profile.csv) gives three separate counts for each codon under exact matching.

We reused [E008](../pause/calibration.csv) and [E122](../arattarget/calibration.csv) rules. The anchor is a 21-letter word at index 6. It must identify one position among the selected control regions of known genes on chromosomes 1 and 10. Count different start controls once for each gene, position, tag and full read. Require 150 or more start hits in a tag group. Require a mode of 11 through 20 letters with at least 1.4 times the second count. E008 used up to the first 15,000 control hits. The refit used 120,596 control hits. See [control words](../pause/ctrl.py) and the [scan](../public_methods/rat_control.c).

[control.csv](control.csv) records start counts and a diagnostic at other anchors. For SRR9596299, both offset sets use all stop controls. The stop at +0 would have a terminating P site at −3. We compared −12 through +6. The 31-letter group peaked at −3 with 371 different reads. The 30-letter group peaked at −6 with 372, compared with 170 at −3. Other translating ribosomes can occupy earlier codons. We kept the planned start calibration. The stop check cannot certify the exact offset. In −27 through −9, 3,773 of 6,658 different reads fell in the expected frame. These windows overlap. A frame preference does not resolve every read.

[Length tests](lengths.csv) retain or omit one accepted group. [Offset tests](shifts.csv) move all accepted estimates by one letter or one codon in either direction. These are sensitivity checks. A shift of +1 would put the five estimates at +104 on +105. Neither one-letter shift creates an exact +102 peak under the refit. We did not choose an offset to favor a particular codon.

Count modes are all reads, different full reads, different estimated RNA inserts, a tag check and different insert starts. The tag check groups by start, length and the seven putative random letters at indices 1–2 and t−5 through t−1. Each group counts once per estimated P position. These are sensitivity checks for duplicates. Distinct tags can contain errors. Distinct original fragments may share an insert. No mode measures the number of original molecules reliably.

## Reproduction

From this directory use Python 3.11 or later. The offline check uses the standard library. It checks the positions against E008 and E122 and rebuilds the summary tables from the saved anonymous records. It cannot verify the extraction of sequences without the original data.

```sh
python3 check.py
```

We used existing E008 prefix scans and the E122 scan. Given the two working directories, repeat the calculations as follows. The first three commands replace tables here. Keep raw extracts outside the repository.

```sh
python3 extract.py "$FULL_SCAN" "$PREFIX_SCANS"
python3 analyze.py
python3 run_coverage.py "$ENA_TABLES"
python3 check.py
```

To rebuild those inputs from the public archives, use curl, a C compiler and zlib. Allow about 3 GB of temporary space. We did not download these archives again for E125. The commands below reuse the [E008 scripts](../public_methods/reproduce.py) and [E122 scripts](../arattarget/run.py). They check the prefix and full-file hashes. The live reference tables can change. Use a fresh temporary directory.

```sh
set -e
W=$(mktemp -d)
PREFIX_SCANS="$W/research/work"
FULL_SCAN="$W/full"
ENA_TABLES="$W"
mkdir -p "$PREFIX_SCANS" "$FULL_SCAN"
PYTHONPATH=../public_methods python3 - "$PREFIX_SCANS" <<'PY'
import os, sys, reproduce
os.chdir(sys.argv[1])
reproduce.rat()
PY
cp "$PREFIX_SCANS/ctrl.tsv" "$FULL_SCAN/ctrl.tsv"
curl -fsSL 'https://api.genome.ucsc.edu/getData/sequence?genome=rn7;chrom=chr20;start=54422979;end=54423625' -o "$FULL_SCAN/rn7.json"
(cd ../arattarget && python3 archive.py "$FULL_SCAN" && python3 run.py "$FULL_SCAN")
for study in SRP264878 SRP211959; do
  curl -fsSL "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$study&result=read_run&fields=run_accession,sample_alias,read_count,fastq_md5&format=tsv" -o "$ENA_TABLES/$study.tsv"
done
python3 extract.py "$FULL_SCAN" "$PREFIX_SCANS"
python3 analyze.py
python3 run_coverage.py "$ENA_TABLES"
python3 check.py
```

Use the following commands to check the archived periodicity code separately. Compare the reported MD5 with the value above.

```sh
curl -fsSL 'https://zenodo.org/api/records/3579508/files/schumanlab/ribotools-v1.0.zip/content' -o "$W/ribotools.zip"
python3 -c "import hashlib,sys; print(hashlib.file_digest(open(sys.argv[1],'rb'),'md5').hexdigest())" "$W/ribotools.zip"
unzip -p "$W/ribotools.zip" '*/main_periodicity.cpp' | sed -n '66,169p'
```

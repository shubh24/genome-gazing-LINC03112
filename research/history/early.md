# Early LINC03112 analyses

This record covers exploratory work before the research directory. The [original conjecture](https://conjectures.claude.com/genome-gazing/25) concerns a conserved peptide with a role beyond control of DHRSX. The tests below cannot establish release of a completed peptide or its function.

[files.txt](files.txt) lists original source files and derived results relative to the project root. It excludes raw sequences, public archive tables, executables and temporary files. Retrieve external inputs separately. Use a fresh isolated working copy. Some scripts overwrite results. Others skip existing outputs or wait for input files. Keep Python assertions on. Use Python 3.11 or later, curl, a C compiler and zlib. Obtain NCBI SRA Toolkit separately. The original vdb-dump version was 3.4.1. Check archive sizes before download. Full scans require tens of GB.

These three checks use only derived tables. The last rewrites stage_summary.csv.

```sh
(cd rawcheck && python3 verify.py)
(cd fullrat && python3 verify.py)
(cd development && python3 summarize.py)
```

## Human reference and conservation

Use GRCh38 chromosome X, 2,584,026–2,584,154 inclusive on the reverse strand. The interval has 126 coding bases and a stop codon. Frame B starts 106 bases upstream of A and overlaps A in frame +2. The X and Y reference copies agree within A. They are not independent observations.

| Root input | Source |
|---|---|
| human.json | [UCSC sequence](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chrX;start=2584025;end=2584154) |
| blocks.maf | [Chromosome X alignment](https://hgdownload.soe.ucsc.edu/gbdb/hg38/multiz100way/maf/chrX.maf), bytes 232166064–232205000 inclusive. Check the [offsets](https://api.genome.ucsc.edu/getData/track?genome=hg38;track=multiz100way;chrom=chrX;start=2584025;end=2584154) before reuse. |
| alignment.json | [Ensembl EPO](https://rest.ensembl.org/alignment/region/homo_sapiens/X:2584026-2584154:-1?species_set_group=mammals;method=EPO;content-type=application/json) |
| extended.json | [Ensembl EPO extended](https://rest.ensembl.org/alignment/region/homo_sapiens/X:2583897-2584283:-1?species_set_group=mammals;method=EPO_EXTENDED;content-type=application/json) |
| phylo.json | [UCSC phyloP100way](https://api.genome.ucsc.edu/getData/track?genome=hg38;track=phyloP100way;chrom=chrX;start=2583896;end=2584283) |

Run `python3 check.py > results.txt`. The code checks the reference orientation and the first five alignment blocks. It rejects missing, discontinuous, gapped or ambiguous projections. A failed projection does not establish gene loss. Of 38 retained nonhuman UCSC projections, 30 matched the human peptide exactly. The Ensembl extended comparison gave 10 of 12. The sets overlap. The aligned zebrafish copy differed at position 12. Different copies can give different results.

The first, second and third codon positions had 37, 1 and 433 differences. Their mean phyloP scores were 2.364, 2.685 and 1.083. The neighboring windows lacked this pattern. Across bases 4–123, the amino acid stayed the same at 450 of 460 changed positions in A. The shifted groupings gave 16 and 48. Counting each position, alternate base and alternate codon once gave 69, 4 and 6 out of 76. Shared ancestry repeats changes. These descriptive totals support selection on A. They cannot isolate independent selection on B. The printed binomial tail for 47 of 99 assumes equal, independent sampling. It cannot test the pooled human data reliably.

## Archive inputs

Use the [ENA file report](https://www.ebi.ac.uk/ena/portal/api/filereport) with accession equal to the study or run, result read_run, format tsv and the following fields. Retain headers. Replace STUDY with the accession.

| Destination | Fields |
|---|---|
| human71/STUDY.tsv | run_accession,study_accession,sample_accession,experiment_title,sample_title,sample_alias,library_strategy,scientific_name |
| rawcheck/STUDY.tsv and fullrat/STUDY.tsv | run_accession,scientific_name,experiment_title,sample_alias,library_strategy,read_count,fastq_bytes,fastq_ftp,fastq_md5 |
| aws-runs/expected.tsv and individual stem/metadata.tsv and neuron/metadata.tsv | run_accession,read_count,base_count,library_layout,sample_title |
| development/mouse.tsv | run_accession,experiment_title,sample_title,read_count,base_count,library_layout,library_strategy |

Save each SRA record from `https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve?acc=RUN` as RUN.json next to its download script. Replace RUN with the accession. Check name, size and MD5 against the SRA record. The archive URL is `https://sra-pub-run-odp.s3.amazonaws.com/sra/RUN/RUN`. Name the file RUN without an extension. FASTQ and SRA checksums differ.

## Human pool and processed ribosome tracks

In human71 retrieve SRP048825, SRP071232, SRP071235, SRP109126, SRP328685 and SRP524765. Run `python3 index.py`. The title filter found 83 candidate runs among 206 records. These six studies do not reconstruct the published 71-study pool. No study breakdown of the 47 A, 52 B and 25 other footprints was available. The pool covers codons 2–34. It cannot test codon 35. A biosample identifier does not identify a donor. Blank counts are unknown.

Install NumPy and pyBigWig. Save each [GWIPS](https://gwips.ucc.ie/downloads/) BigWig at `/tmp/linc-TABLE.bw`. The historical URL is `https://gwips.ucc.ie/downloads/download.php?tableName=TABLE&assemblyName=hg38`. Use Chen20_RiboProElong_global_child, Haas20_RiboProElong_global_child, Tanenbaum15_All_ribopro_track and Werner15_All_ribopro_track. Run `python3 pause.py` at the root. These tracks lacked target measurements and intervals in the first 2,781,479 X bases. The empty signals in pause.csv are missing values. They cannot exclude a pause.

## Raw read pause screen

Retrieve the four study tables below in rawcheck. The earlier mouse metadata checks also covered SRP429843 and ERP006908. No mouse read contributed to this screen. In fullrat retrieve SRP211959. In both directories copy human.json from the root and obtain [rn7.json](https://api.genome.ucsc.edu/getData/sequence?genome=rn7;chrom=chr20;start=54422939;end=54423579) and [pair.json](https://rest.ensembl.org/alignment/region/homo_sapiens/X:2584026-2584154:-1?species_set=macaca_mulatta;method=LASTZ_NET;content-type=application/json). Verify that the first two aligned sequences are human X and rhesus X 2,159,375–2,159,503 on the reverse strand. Ensembl results can change. The scripts require both references even for rat alone.

| Study | Runs | Prefix matches | Cover codon 35 |
|---|---|---:|---:|
| SRP211959 rat hippocampus | SRR9596297 and SRR9596299 | 87 | 51 |
| SRP264878 rat cultures | SRR11853162 and SRR11853163 | 4 | 1 |
| SRP328685 human | SRR15175564 and SRR15175565 | 1 | 0 |
| ERP111066 macaque | ERR2812366 | 1 | 0 |

For each rawcheck run download the first N compressed FASTQ bytes from the ENA fastq_ftp URL over HTTPS. Set N to the bytes column in runs.csv. Use the inclusive range 0 through N−1. Match prefix_md5 before scanning. Save as `/tmp/linc-RUN.gz`. Isolate these seven files from other temporary data. In rawcheck run `python3 audit.py`, then `python3 verify.py`. The seven incomplete, nonrandom prefixes gave 32,064,214 complete records. They cannot estimate study rates.

For fullrat, place only the complete SRR9596299.fastq.gz in the Downloads directory of an isolated account. Run the same two commands in fullrat. Confirm the completed file MD5 and 31,248,323 reads. The earlier 73 matches are part of the 124 complete-file matches. There were 91 distinct sequences and 63 matches covering the codon. The 124 matches in this run are unrelated to the 124 pooled human footprints.

Both screens take the first forward exact match of 21 or more bases. They test offsets 13–19 from the estimated read start. Only offset 14 made codon 35 the largest distinct count in codons 27–41 of the complete rat run. The tests lack read-length calibration. A fragment covering codon 35 does not locate the ribosome there. The original rat peak came from the published study. This check did not establish a new conserved pause.

## Human neural development

Use [GSE100007](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE100007). In aws-runs/expected.tsv combine these 12 run records with one header. Each row pairs samples by stage and replicate number. These are not separate donors.

| Stage | Ribosome runs | RNA runs | Ribosome matches at 21 bases | RNA matches at 21 bases |
|---|---|---|---|---|
| Embryonic stem cells | SRR5680913, SRR5680914 | SRR5680915, SRR5680916 | 5, 17 | 2, 3 |
| Neural precursors | SRR5680917, SRR5680918 | SRR5680919, SRR5680920 | 69, 71 | 26, 89 |
| Day 14 neurons | SRR5680921, SRR5680922 | SRR5680923, SRR5680924 | 108, 157 | 70, 35 |

Copy human.json to stem, neuron and aws-runs. Save [region.json](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chrX;start=2583965;end=2584214) in each. Make vdb-dump available at aws-runs/vdb-dump and /tmp/linc-ncbi/bin/vdb-dump. Use a private temporary environment. The early scripts have fixed paths. The stem and neuron folders require metadata.tsv for SRR5680913 and SRR5680921 respectively. Keep those two verified SRA files in the isolated account's Downloads directory through the comparison.

**Storage warning.** The older aws-runs/resume.py removes each of its four local SRA files after validation. Run it only on disposable copies in a clean directory. It uses the four RUN.json files for SRR5680914, SRR5680917, SRR5680918 and SRR5680922. It leaves candidate reads and validation summaries. Check that all four verified.json files exist before continuing.

```sh
(cd stem && bash screen.sh && python3 check.py && python3 summarize.py)
(cd neuron && bash screen.sh && python3 check.py && python3 summarize.py && python3 compare.py)
(cd aws-runs && cc -O3 screen.c -o screen && python3 resume.py)
python3 compare_stages.py
```

The C screen uses exact and near matches across the extended region. The final comparisons require a consecutive exact match of 21 or 30 bases inside A. Synthetic checks use 298 positive cases and one negative. The initial neuron comparison found 24 matches spanning codon 35 from five distinct sequences. These are coverage counts. The optional neuron/calibrate.py uses the first three million reads from each available initial archive and coding controls from [chromosome 19](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr19.fa.gz) and [refGene](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/refGene.txt.gz). Save these as /tmp/linc-chr19.gz and /tmp/linc-refGene.gz. The original saved calibration covers neuron 1 only. Control agreement did not reach 60% with at least 100 controls. The early data do not resolve A versus B.

For matched RNA, save [locus.json](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chrX;start=2567100;end=2609300) and the six RNA RUN.json files in rna-pairs. Retain the RNA archives for the later development analysis.

```sh
cd rna-pairs
cc -O3 scan.c -o scan
python3 fields.py
python3 fetch.py
python3 measure.py
python3 compare.py
```

Check six output rows. The scripts scanned 2,076,865,812 RNA reads. They checked the archive sizes, checksums and retrieved candidate records. Use matches per 100 million reads within each archive. Divide the ribosome rate by its paired RNA rate. Counting each different full read once gives ratios of 0.57 and 0.70 in stem cells, 2.54 and 0.99 in precursors, and 0.38 and 1.01 in neurons. Only one set showed a distinct precursor peak. Duplicate sequences may come from different molecules. A footprint can reflect arrival or residence time. These ratios cannot measure completed peptides.

## Human RNA and the shared exon

In development save [last.json](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chrX;start=2566028;end=2567292). The comparison used the last exon in all five local RefSeq models. Some GENCODE v47 models omit some or all of it. To inspect the annotations, query UCSC hg38 tracks ncbiRefSeq, wgEncodeGencodeCompV47 and rmsk over chrX 2566028–2609167 in zero-based half-open coordinates. The scans require the six local RNA archives, the previous reference files and rna-pairs/fields.py.

```sh
cd development
cc -O3 scan.c -o scan
python3 human.py
python3 verify_human.py
python3 score.py
python3 human_check.py
```

The mean 21-base signal for A increased 4.55 times in precursors and 5.89 times in neurons relative to stem cells. The corresponding last-exon values were 5.22 and 5.71. This comparison used equal weights for two samples per stage. The code also tests shorter shared windows, both directions, 30-base matches and different full sequences. The excluded repetitive column is a placeholder. The trimmed check limits reads to a visible adapter and removes three leading bases and ten bases before that adapter. Its two remaining stem matches make the estimated ratio unstable.

**Correction.** The shared exon is a proxy. These relative signals cannot establish a constant fraction of complete RNA versions. Only four reads crossed the proposed join with 12 bases on each side. Three came from precursor 2 and one from neuron 1. The join alone does not establish the start of the transcript. A later long-read analysis found a large difference between two retained forms in another cell line. Different first exons, relative abundance, reading frame and speed of RNA production are separate questions.

## Mouse RNA during development

Use [GSE96107](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96107), ENA SRP101791. The runs are SRR5339940 and SRR5339941 for stem cells, SRR5339942 and SRR5339943 for precursors, and SRR5339944 and SRR5339945 for cortical neurons. Save mouse.tsv in development. Obtain [mm39.2bit](https://hgdownload.soe.ucsc.edu/goldenPath/mm39/bigZips/mm39.2bit) and [t2t.2bit](https://hgdownload.soe.ucsc.edu/hubs/GCA/964/188/535/GCA_964188535.1/GCA_964188535.1.2bit). Save [reference.fa](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=OZ077248.1&seq_start=492541&seq_stop=492669&rettype=fasta&retmode=text) as FASTA.

```sh
cd development
cc -O3 homolog.c -o homolog
cc -O3 pairscan.c -o pairscan
python3 fetch_mouse.py
python3 mouse.py
python3 mouse_score.py
python3 mapping.py
python3 t2t.py
python3 mouse_exact.py
python3 confirmed.py
python3 check_mouse.py
python3 summarize.py
```

Run the last command after both species are complete. The discovery scan used similarity to the projected human and rat peptides. The scoring step required at least seven consecutive matches, at least 11 total and no more than two mismatches. Eighteen precursor 2 pairs gave a consensus across 126 coding bases. This sample helped define the query. Precursor 1 provides a separate check. The exact sequence was absent from the early mm39 search. The newer C57BL/6J assembly has an exact match on chromosome 7, positions 492541–492666, followed by a stop. The final comparison uses 129 bases. The initial 126-base screen is a sensitivity check.

The 30-base exact test counts each pair once, on either end in either direction. Stem cells gave 0 and 1, precursors 8 and 19, and neurons 1 and 7. The 40-base test and a separate check of both ends within 1,500 bases of the start gave the same stage order. A shared 22-base region also occurs on chromosome 15 at 88906901–88906922. In neuron 1, 251 of 253 short matches also matched the second location over at least 30 bases. The 21-base mouse results are unsuitable for stage comparisons. Only one stem pair passed the main test. A precise fold change is unreliable. The mouse test measured local RNA coverage. It did not reconstruct the complete RNA or measure ribosome activity.

## Additional inputs for the later evolution check

From the project root, retrieve human.json and extended.json as above. The script research/evolution/audit.py reads the first 300,000 bytes starting at the same block as blocks.maf. The historical file starts with the exact contents of blocks.maf. Its SHA-256 is `dddc4538f2b0aca9f4a4a493208119630386244b4dcf16e2e12b946892a95c9c`.

```sh
curl -fsSL --max-filesize 300000 -r 232166064-232466063 https://hgdownload.soe.ucsc.edu/gbdb/hg38/multiz100way/maf/chrX.maf -o research/evolution/region.maf
(cd research/evolution && python3 audit.py)
```

If the range differs, check the UCSC block offsets and confirm that the first reference row starts at hg38.chrX 2584025. Do not use a different alignment as an exact reproduction. The later code needs neither span.maf nor the complete paper.

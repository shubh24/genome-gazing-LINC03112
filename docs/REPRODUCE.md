# Reproduce the results

Use a clean working copy. The programs use relative paths. Some programs replace their output files. Use Python 3.11 or later with assertions enabled. Run commands from the repository root unless a command changes the directory.

## Local checks

These commands require no network access. The first command checks the figures against saved tables and tests local links. It does not verify the raw downloads. The other commands repeat selected calculations.

```sh
python3 scripts/check.py
python3 check.py
(cd rawcheck && python3 verify.py)
(cd fullrat && python3 verify.py)
(cd development && python3 summarize.py)
(cd research/frames && python3 recount.py)
(cd research/evolution && python3 audit.py)
```

## Original human RNA percentages

Install DuckDB in a separate Python environment. We used version 2.0.1. Use curl with byte range support. The [source record](https://zenodo.org/records/16897791) has a large ZIP file. The commands retrieve selected files. The server must support range requests. Compare the files with the [saved checksums](../research/longreads/verified_files.csv). The ZIP reader also checks each entry.

```sh
cd research/longreads
curl -fsSL https://zenodo.org/api/records/16897791 -o record.json
curl -fsSL --max-filesize 131072 -r -131072 https://zenodo.org/records/16897791/files/V47.zip -o index.tail
python3 parts.py final_expression.parquet final_classification.parquet
python3 counts.py
python3 parts.py final_transcripts.fasta final_transcripts.gtf hybrid.fasta
python3 verify.py
```

The count script checks the two LINC03112 model IDs against the classification table. The sequence check uses the reverse strand of the reference for the two predicted products. Compare the transcript positions with [the exon records](../research/longreads/locus.gtf). The atlas groups reads into models before our analysis. Those assignments are an input.

## Independent tests

- For earlier RNA and ribosome data, use the [historical methods](../research/history/early.md). The [archive inventory](../research/archives.csv) lists source URLs and original intermediate file names. Raw intermediates are not part of this checkout.
- For GTEx tissues, human donor joins, mouse long reads and rat calibration, use the [public runners](../research/public_methods/README.md). Start in research. These programs use temporary storage. Check the size of each download first.
- For human long reads, see the [replication report](../research/replication/report.md). Run `sh restore.sh` in research/replication in an isolated environment. It downloads data and installs pysam locally. For the annotation check run `sh fetch_ont.sh` and `python3 ont.py`.
- For frame calibration, see [the thresholds](../research/frames/report.md). The full analysis requires original candidate tables, ENA prefixes from download.py, and UCSC hg38 [chromosome 19](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr19.fa.gz) and [refGene](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/refGene.txt.gz) in /tmp/linc-chr19.gz and /tmp/linc-refGene.gz. Prefix lengths can vary. Use recount.py for the exact saved controls.

## Human coverage and side analyses

Use pyBigWig with remote support. This separate procedure keeps sample metadata locally. Do not commit the metadata. Check the [source size and hash](../research/othercells/source.json). The first file exceeds 1 GB. The analysis stops if expected coverage files are missing.

```sh
cd research/othercells
curl -fsSL https://snaptron.cs.jhu.edu/data/srav3h/samples.tsv -o samples.tsv
curl -fsSL 'https://snaptron.cs.jhu.edu/srav3h/snaptron?regions=chrX:2567293-2567294' -o nearby.tsv
curl -fsSL https://pmc-oa-opendata.s3.amazonaws.com/PMC5738408.1/41467_2017_2330_MOESM5_ESM.xlsx -o labels.xlsx
cd ../neural
mkdir -p coverage
python3 screen.py
python3 parallel.py SRP056822 SRP124299 SRP126560 SRP041179 SRP047194 SRP094424 SRP041159
python3 coverage.py
python3 changes.py
python3 metabolic.py
python3 draw.py
cd ../context
curl -fsSL https://snaptron.cs.jhu.edu/data/gtexv2/samples.tsv -o ../tissue/samples.tsv
curl -fsSL 'https://snaptron.cs.jhu.edu/gtexv2/snaptron?regions=chrX:2567293-2583843&exact=1' -o ../tissue/junction.tsv
curl -fsSL https://ftp.ncbi.nlm.nih.gov/geo/rnaseq_counts/GSE100nnn/GSE100007_norm_counts_TPM_GRCh38.p13_NCBI.tsv.gz -o tpm.gz
python3 recheck.py
```

## Mouse short reads

Use cc and NCBI SRA Toolkit vdb-dump on PATH. The six archives require about 17 GB. Allow at least 45 GB free for files and working space. Use an isolated system with an unused /tmp/linc-mouse-isoforms directory. The program keeps downloads there for verification.

```sh
(cd development && cc -O3 pairscan.c -o pairscan)
cd research/mouse
python3 keys.py > window.keys
python3 rescan.py 1 3 5 0 2 4
python3 quantify.py
python3 verify.py
python3 depth.py
python3 splice.py
```

## Peptides and spectra

Use the [Cao study guide](../research/peptide/report.md) for the published peptide lists. For spectra, read the [search settings](../research/spectra/methods.md). Keep the saved findings.txt for the candidate sequences. The indexed download uses multiple requests per file. A new run can have a different prefix count. The total number of scans should agree. A later UniProt release can change the competitors.

```sh
(cd research/peptide && python3 restore.py --reference-only)
cd research/spectra
python3 ranges.py index
python3 ranges.py
python3 audit.py
python3 score.py
python3 compete.py
python3 nulltest.py
```

These instructions describe the original analysis and later checks. We have not repeated every remote download from a fresh checkout. Retain the source version and error message if an external service changes.

## Later mechanism tests

- [NGN2 and accessibility](../research/switch/README.md) uses public peak files.
- [Organoid time course](../research/need/README.md) uses the local neural coverage tables.
- [End of A](../research/product/report.md) uses the stored reference alignment.
- [RNA removal](../research/decay/README.md) uses GENCODE 47, both atlas tables and the human screen.

## Natural variation and cell studies

Start in the linked directory for each test. The reports specify the public inputs and commands.

- [Human small variants](../research/natural/README.md) uses byte ranges from gnomAD and database queries.
- [Human deletions and animal alignments](../research/disruption/README.md) includes an offline check and a separate refresh option.
- [Nuclear RNA](../research/production/README.md) compares cell fractions.
- [DNA binding](../research/regulators/README.md) checks the two start regions.
- [Membrane prediction](../research/location/README.md) uses a local shuffle test.
- [Neural cell types](../research/celltypes/README.md) uses run metadata and local coverage intervals.

## Search for loss of both copies

The [large deletion analysis](../research/copyloss/README.md) reads aggregate structural variants and clinical intervals. The [small change analysis](../research/bothcopies/README.md) checks earlier releases and phased panels. The [health search](../research/healthlinks/README.md) uses identifier queries and controls. The [RNA analysis](../research/rnaalleles/README.md) includes a local synthetic test. The [animal check](../research/animalcheck/README.md) uses locus maps and local sequence searches.

## Regulation and peptide catalogs

Start with the [RNF2 coverage and binding checks](../research/brake/README.md). Use the same downloaded intervals for the [per-base check](../research/rnfcheck/README.md). The [matched neural series](../research/neuralreg/README.md) and [catalog comparison](../research/finished/README.md) give separate instructions and sources.

## Mouse RNA in GSE222464

See the [shared methods](../research/gse222464/METHODS.md) for the full download, sample checks and analysis. The two reports give the [Rnf2](../research/mouse_rnf2/README.md) and [Kdm2b](../research/mouse_kdm2b/README.md) checks. These commands use only the saved files. They verify the tables, repeat the comparisons and regenerate the plot. They do not require the 42 GB of raw archives.

```sh
python3 scripts/check.py
(cd research/gse222464 && python3 audit.py && python3 summarize.py && python3 draw.py)
(cd research/mouse_kdm2b && python3 test_joins.py && python3 verify_results.py)
```

## Human RING1 and RNF2 tests, SERCA2 and TUNAR

The following checks use the saved tables. Python 3.11 or later is sufficient. They are also part of the main check.

```sh
(cd research/ringpair && python3 verify.py)
(cd research/brainserca && python3 check.py)
(cd research/tunar && python3 check.py)
(cd research/sercacheck && python3 draw.py)
```

The [human RNA methods](../research/ringpair/METHODS.md) include the six H9 raw libraries and controls in other cell lines. The [HeLa protein methods](../research/sercacheck/README.md#repeat-the-analysis) use selected ranges of three Thermo files. The [comparison of RNA levels](../research/sercacheck/context.md#repeat-the-analysis) uses separate HeLa and neural studies. The [human brain search](../research/brainserca/METHODS.md) uses the deposited peak lists. The [extra comparison for scan 3760](../research/sercacheck/brain.md#reproduction) uses the same protein reference and one of those lists. The [TUNAR benchmark](../research/tunar/README.md#repeat-the-checks) separates computer predictions, catalog entries and experimental measurements. Use different temporary directories for these procedures. Keep the large files outside Git.

## SERCA2 models

Run `(cd research/sercamodel && python3 check.py)` to check the saved tables. The [simulation methods](../research/sercamodel/METHODS.md) give separate commands for the fixed structure scores, the archived trajectories and a new dynamics run. Only the latter two require the local audit archive.

## Sarcolipin benchmark

The [reproduction guide](../research/sarcolipin/REPRODUCE.md) covers the fixed decision rule, the eight runs, independent scoring, a second crystal structure and the additional test from the measured position. The main offline check includes all three sarcolipin table checks.

## RNA starts and paired comparisons

The [methods and commands](../research/synthesis/METHODS.md) cover the FANTOM5 tracks, 186 earlier coverage files, the sequence scan and the two archive checks. Run `(cd research/synthesis && python3 check.py)` for an offline check.

## Research guide

Run `python3 scripts/guide.py --check` from the root to validate the [JSON registers](../evidence/README.md), regenerate pages in memory and compare them to disk. The main offline check includes this step. Use `--write` only to refresh generated files after editing the registers or the RNA chart inputs.

## Four parallel tests

The [human neuron protocol](../research/initiation/METHODS.md) gives commands for the 12 public SRA files and the [independent position check](../research/initiation/audit/README.md). The [candidate screen](../research/startfactors/METHODS.md), [RNA lifetime comparison](../research/turnover/METHODS.md) and [animal comparison](../research/animalstarts/METHODS.md) have separate inputs. The offline checks use the saved summaries. Run `python3 scripts/check.py` from the repository root.

## Mammal start regions and bird and fish comparisons

See the [combined commands and inclusion rules](../research/kozak/METHODS.md), [mammal alignments](../research/kozak_mammals/METHODS.md), [direct primate references](../research/kozak_apes/METHODS.md), [other mammal references](../research/kozak_outgroups/README.md) and [published model files](../research/kozak_measure/METHODS.md). Run `python3 scripts/check.py` at the repository root for all offline checks.

## Search for intact A in human tissue

Use the [identity tests](../research/aidentity/METHODS.md), [short protein controls](../research/acontrols/METHODS.md), [brain fractions](../research/amembrane/METHODS.md) and [neural protein lists](../research/aneural/METHODS.md) for the sequence comparisons. The [last codon check](../research/aend/METHODS.md) reuses the E010 and E058–E060 files.

The [published protein tables](../research/aintact/METHODS.md) and [direct spectrum search](../research/aprotein/METHODS.md) cover overlapping material from one study. The direct search downloads about 12.16 GB plus small probes. Keep its temporary files for the [control](../research/aprotein/CONTROL.md), [competing sequences](../research/aprotein/COMPETITION.md) and [sensitivity checks](../research/aprotein/SENSITIVITY.md). The [PhyloCSF comparison](../research/framepost/README.md) has separate commands. The [Relome review](../research/framepost/RELOME.md) has no independent map calculation.

## Review and conservation of the proposed sites

[The source review](../research/pondaudit/README.md) identifies the article and states which models we did not repeat. [The tail comparison](../research/pondaudit/TAIL.md) uses the earlier local alignment and variant table. [The fish comparison](../research/pondfish/README.md) gives the reference accessions, corrected intervals and commands. Both folders include an offline check.

## Protein measurements, reading past the stop and jawless fish

- [E101](../research/aneurons/METHODS.md) and [E107](../research/areader/METHODS.md) use the same six PXD035950 neuron files. The first method also uses eight cortex files. Keep converted inputs outside Git. Check the parser, runtime and Sage hashes before comparing versions. For the separate E107 adult test use the verified liquid file from E102. Exclude the pellet file that failed its checksum.
- [E102](../research/afractions/README.md) reuses PXD027456 from E085. [E106](../research/aneuralfractions/METHODS.md) uses PXD041543. Read the coverage and control counts before comparing brain and motor neuron fractions. A mass table can include scans for which no fragment data were retrieved.
- [E103](../research/aintactdev/METHODS.md) uses PXD008795 neural peak lists. Its adult supplement covers assignments only. [E109](../research/abond/README.md) reuses the two hypothalamic files. Keep the settings for cysteine separate.
- [E104](../research/aextension/METHODS.md) requires the earlier RNA and ribosome inputs for a full run. The structure scan uses Infernal 1.1.5 and five Rfam models. [E105](../research/adeep/METHODS.md) uses a C++17 compiler and two new fish assemblies. The offline checks use the saved tables.
- [E108](../research/apumps/README.md) uses the same GSE67528 data as E014 and E045. The original calculation uses Python 3.12 or later.

## Actin and the modified start of A

[E110](../research/aformula/README.md) uses the saved forms and counts from E102 and E106. Its formula check needs no downloads. The brain study calls the modified start form 18. The motor neuron test calls it form 5. Both use a mass window of five parts per million. Keep the original assignments separate from the new scores.

The earlier [brain fragment table](../research/afractions/proxi_scores.csv) has 29 distinct spectra for this form. The [motor neuron table](../research/aneuralfractions/scores.csv) has 73. Each table repeats spectra under two scoring rules. The repository check verifies the overlap counts using the original primary rule.

The [brain selection](../research/aactin/METHODS.md) specifies how to obtain the recorded 82 spectra from the 299 scan entries. The [mixture test](../research/amixture/METHODS.md) uses those same 82. The [time comparison](../research/aretention/METHODS.md) requires the 299 scan entries only. The [motor neuron comparison](../research/amotoractin/README.md) uses the first 24 runs and a saved selection of 66 spectra. The timing of an interrupted transfer cannot reproduce a sample. Use the saved selections. The [reference comparison](../research/atwins/README.md) gives the source and release of the protein list. All six offline checks use only saved tables.

## Fish reading and mammal conservation

See the [two fish studies](../research/afishreading/METHODS.md), [48-hour conversion](../research/afishreading/g11.md) and [mammal comparison](../research/acoremap/METHODS.md). The main validator checks the saved outputs offline. To regenerate the day 5 diagram run `python3 research/afishreading/end_chart.py` from the repository root.

## Rat protein data and the original zebrafish reads

Follow the separate methods for [intact rat brain measurements](../research/aratintact/METHODS.md), [rat pieces](../research/aratpieces/METHODS.md) and [individual rat cells](../research/aratcell/METHODS.md). The main offline check also compares the rn7 sequence, the joined fragments and the predicted mass before chemical changes. Follow the [day 5 raw check](../research/afishraw/METHODS.md) to reproduce the original read counts. This is the same library as the day 5 track in E116. The diagram now also uses the saved raw insert counts.

[The complete rat reading check](../research/arattarget/METHODS.md) uses the run from E008 and E072. To rebuild the [rat diagram](../research/arattarget/rat_reading.svg), run `python3 research/arattarget/rat_reading.py`. It reads the rat and human predictions, the three proposed pieces and the full run counts. Add `--check` to compare with the saved file.

The [slice follow-up](../research/aratslices/METHODS.md) reuses E119. It links the public index to instrument scans. Network failures can affect which spectra a later search retrieves.

See the [Biever protein search](../research/aratbiever/METHODS.md), [rat position test](../research/apause35/METHODS.md), [matched coding genes](../research/adapairs/METHODS.md) and [mouse comparison](../research/amouse35/METHODS.md). Use the saved selection and request record for the E124 results at the pause. The guide and repository checks use local files only.

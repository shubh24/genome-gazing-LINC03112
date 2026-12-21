# Reproduce the NGN2 spectrum search

20 December 2026. [Plan](PLAN.md) · [Findings](README.md)

## Source files

- [Duffy and colleagues](https://doi.org/10.1038/s41593-022-01164-9) measured proteins in human neurons grown from stem cells and in human brain tissue. They selected low molecular weights and used trypsin to cut proteins. They measured the pieces with an LTQ Orbitrap Velos Pro instrument.
- The [PRIDE archive](https://www.ebi.ac.uk/pride/archive/projects/PXD035950) contains the original files and the three search lists. The [file index](https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD035950/files?pageSize=200) gives the sizes and SHA-1 checksums. We use the raw files here. The earlier [search list analysis](../aneural/README.md) used the published table and FASTA lists from the same study. It could not have found the complete A or any of its three standard pieces in those lists. Earlier E058 used a different measurement from the same publication. E042 used another experiment, PXD069736.
- We checked the file hashes for the [published assignments and search settings](../aneural/sources.csv). [Positive controls](positive_controls.csv) use the reviewed human proteins first used for E040. Their full sequences match reported protein assignments in the NGN2 worksheet. A reported protein assignment does not specify the measured fragment. We selected individual sequences after inspecting the assignments and before scoring spectra. These are exploratory controls. The five protein groups have different sizes. The short thymosins are not membrane proteins. The study preselected low molecular weights. The presence of a fragment of a long protein does not establish the length of its source.
- The filenames in [coverage.csv](coverage.csv) are public acquisition names. The units are distinct MS2 records within each file and sequence-form comparisons. These are not counts of individuals. We did not use clinical or individual data.

## Commands

Use Python 3.11 or later and curl. The Python scripts use the standard library. Follow [the shared reader instructions](../areader/METHODS.md) for ThermoRawFileParser v2.0.0-dev and .NET 8.0.28. Set `reader` to the absolute folder with `runtime/dotnet` and `reader/ThermoRawFileParser.dll`. Run from this folder. Use a new temporary folder outside Git. We checked that local space was sufficient before starting. The 14 raw files total 2,110,174,984 bytes. The complete run used less than 6 GB of temporary space, including converted files.

```sh
set -e
work=$(mktemp -d)
ref="$work/human.fasta.gz"
curl -fsSL --retry 3 'https://rest.uniprot.org/uniprotkb/stream?format=fasta&compressed=true&query=proteome%3AUP000005640%20AND%20reviewed%3Atrue&includeIsoform=true' -o "$ref"
curl -fsSL --retry 3 'https://static-content.springer.com/esm/art%3A10.1038%2Fs41593-022-01164-9/MediaObjects/41593_2022_1164_MOESM3_ESM.xlsx' -o "$work/stable2.xlsx"
for group in NGN2 prenatal_cortex adult_cortex
do
    python3 -B fetch.py "$work" "$group"
    python3 -B convert.py "$work" "$reader" "$group"
    python3 -B analyze.py "$work" "$group"
done
python3 -B verify_inputs.py "$work" "$ref"
python3 -B results.py "$work"
python3 -B competition.py "$work" "$ref"
python3 -B cysteine.py "$work" "$ref"
python3 -B competition.py "$work" "$ref" --cys
python3 -B check.py
```

The original UniProt file has 42,545 sequences including isoforms. We used the saved E040 reference. The SHA-256 is `4d15a4f2c5ed0eba1fa20b82ed4dcbcb7891510ff22bb874cbf51204311e1ece`. Changing the release or the compression can change the digest. In this case report a new version and review the control entries and alternative assignments. Only the last command runs the offline checks on the saved counts.

The downloader resumes after timeouts. A prenatal parameter file needed a repeat request. One adult transfer stalled near the end. A fallback command for the last 10 MB or less is `python3 -B resume.py "$work" adult_cortex adult_cortex_85871.raw`. The analysis requires the full size and SHA-1 to match. The converter uses `-f=0 -L=2` for MGF output of MS2 scans only. The parser exports the original charge, precursor mass divided by charge and measured fragment peaks. We counted all MGF records and checked for missing mass, missing charge and empty peak lists. We did not score empty spectra.

## Search rules

The [target table](targets.csv) lists the neutral masses in daltons. A lowercase m means an oxidized methionine. The acetyl column flags an additional 42.010565 Da on the protein start. We followed the published settings for cysteine protection and the primary precursor tolerance used in the first search. We did not run MaxQuant or reuse its scoring algorithm.

1. The [model](model.py) uses one fixed addition of 57.021464 Da per cysteine. It includes the unmodified methionine and forms with a single oxidized methionine. A mass-compatible pair requires the neutral precursor mass to be within 20 parts per million (ppm) after subtracting zero, one or two times 1.003355 Da. This correction allows selection of a heavier isotope. The [second check](narrow.csv) requires 10 ppm with no correction. The original search settings had a ceiling of 4,600 Da. We also checked expected products above this limit, including uncut A.
2. For each pair, keep up to 50 peaks of highest positive intensity. Predict fragments extending from the initial end (b) and the other end (y). Check charge one and, when precursor charge exceeds two, charge two. Use a tolerance of 0.5 in mass divided by charge, the ion trap setting. Count a peak at most once and a cut site once even when both directions agree. The score adds the fraction of possible cut sites observed and the fraction of selected peak intensity matched. This follows the basic approach in E042 without the earlier study's chemical labels.
3. Require at least five distinct cuts, at least 60% of possible cuts and at least 15% of selected peak intensity. Shuffle the sequence while retaining the final residue. Keep 499 distinct rearrangements after treating isoleucine and leucine as equivalent. Retain original mass, modifications and precursor charge. Require at most four shuffles with scores at or above the target score. This is an exploratory filter. It does not estimate a study-wide false discovery rate.
4. [Best scores](best.csv) show the top pair per group and target. We prefer lower absolute mass error for ties. Peak positions are numbered as cut sites from the beginning. [Alternative assignments](competition.csv) check the top spectrum for each available A, extension or pTUNAR candidate and every passing pair from these targets. Compare against the deposited FASTA for that group and the reviewed human list. Use trypsin/P with up to two missed cuts, lengths 7–45, optional removal of the first methionine, one possible oxidation and possible acetylation at a protein start. Exclude a query and its isoleucine/leucine equivalents. Count each sequence and modification combination once. An alternative that scores higher is a reason for caution. The score alone cannot identify that alternative with confidence.
5. [Cysteine check](cys_summary.csv) is an additional test after the early NGN2 results. The original settings assume protection. The preparation text does not specify this chemistry in detail. Compare fully protected and fully free cysteine, denoted C and c respectively. Select the ten shortest reviewed proteins without an isoform suffix among exact assignments in all three published panels. Require at least one standard piece of length 8–15 with one cysteine and no methionine. The [eleven pieces](cys_controls.csv) follow this rule. Check the same A targets that contain cysteine. [Competing sequences](cys_competition.csv) for passing spectra can have either cysteine form. These controls cannot establish the form of A in these samples.

No search here covers every possible modification, processing event, missed cut or alternative protein. Both the observed mass filter and the score require measurable spectra. A lack of hits cannot tell us if a molecule existed but was lost during preparation or if it was too rare to measure.

## Offline control

The [offline test](check.py) checks the saved sums, mass rules, alternative scores and chemical controls. It also generates example spectra from the three A pieces and complete A. The fragment score assigns each observed peak to the first matching predicted fragment in cut order. Peaks within the same tolerance can compete. Thus a synthetic list of y peaks alone can lose some cut sites even with perfect masses. All four synthetic lists pass the initial cut and intensity requirements. Without peak truncation, complete synthetic lists of both b and y peaks recover every cut site. These software checks do not establish the detection limit of the instrument.

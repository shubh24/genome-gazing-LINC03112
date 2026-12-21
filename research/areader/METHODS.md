# Reproduce the second protein search

20 December 2026 · [Question and decisions](PLAN.md) · [Results](README.md)

## Data and programs

Use Python 3.11 or later and the standard library. Work outside the repository for large inputs and intermediate files. All paths below assume an empty scratch directory W. The code blocks use a shell. These links specify the exact program archives used on Apple silicon.

| Component | Version and source | Digest |
|---|---|---|
| ThermoRawFileParser | [2.0.0-dev for osx-arm64](https://github.com/CompOmics/ThermoRawFileParser/releases/download/v.2.0.0-dev/ThermoRawFileParser-v.2.0.0-dev-osx-arm64.zip) | SHA-256 `6167aca5c4d44bbf35f986192bc249aba9760e138d13bba27791c2da591ac087` |
| Microsoft .NET runtime | [8.0.28 for osx-arm64](https://builds.dotnet.microsoft.com/dotnet/Runtime/8.0.28/dotnet-runtime-8.0.28-osx-arm64.tar.gz) | SHA-512 `d7104e178f06c54d101a413f388ba700317fe8239c1a7f9565b26b96fe8e8134fde9cd113e192204e2ed4fb6312c6641219130f065ad55f129a427c1554c7e02` |
| Sage | [0.14.7 for aarch64-apple-darwin](https://github.com/lazear/sage/releases/download/v0.14.7/sage-v0.14.7-aarch64-apple-darwin.tar.gz) | SHA-256 `6dc2270f311c6f3405bd7baff7ee1d478422ffc19574504af9c5dc5562fa2ac4` |

The standalone macOS program for the parser did not start here. We used its library with the Microsoft runtime. Verify the archive digests. Extract the parser ZIP into W/reader, the runtime into W/runtime and the Sage archive into W. The program from the Sage 0.14.7 archive reports 0.14.6 in its output. Use the archive hash to identify the build. [Sage publication](https://doi.org/10.1021/acs.jproteome.3c00486) and [search settings](https://sage-docs.vercel.app/docs/configuration/database).

## Inputs

1. Download the six NGN2 files from PXD035950 with the [neuron retrieval script](../aneurons/fetch.py). Follow [the neuron report](../aneurons/README.md) for checksums. We verified each raw file against its PRIDE SHA-1. The same spectra occur in E101. These are six instrument runs. E086 checked the original search lists.
2. Use the reviewed human reference in [E085](../amembrane/sources.csv), file ref.gz. Download this file to W. The URL points to a changing database. The [preparation script](prepare.py) requires the exact saved SHA-256 and 20,414 entries. It adds [A and the longer prediction](../aidentity/targets.txt) and the [human B sequence](../evolution/frames.csv). The database has 20,417 targets before Sage generates reversed peptide sequences as decoys. Decoys give a comparison for chance matches. This search does not cover all alternative human proteins.
3. For the separate adult comparison use the smallest combined F3 and F7 file pair from PXD027456, selected before scoring. Use the same files as [E102](../afractions/README.md). These are two fractions from one cortex sample. F3 contains a pellet. F7 is the soluble fraction. Only F7 passed the SHA-1 check here. We excluded F3. See E102 for file verification and transfer retries.

## Commands

Set W to the absolute path of your temporary folder with the programs and reference above. Start in this report folder. You can reuse the verified inputs of E101 and E102. Keep the two sets of files separate.

```sh
set -e
report="$PWD"
python3 ../aneurons/fetch.py "$W/ng" NGN2
mkdir -p "$W/fr"
python3 fetch_liquid.py "$W/fr"
python3 prepare.py "$W"
cd "$W"
for src in ng/NGN2_*.raw fr/F7.raw
do
    code=$(basename "$src" .raw)
    runtime/dotnet reader/ThermoRawFileParser.dll -i="$W/$src" -f=1 -L=2 -b="$W/$code.mzML"
done
sagebin="$W/sage-v0.14.7-aarch64-apple-darwin/sage"
RAYON_NUM_THREADS=5 "$sagebin" --disable-telemetry-i-dont-want-to-improve-sage --batch-size 2 "$report/search.json" -f proteins.fa -o ngout NGN2_*.mzML
RAYON_NUM_THREADS=6 "$sagebin" --disable-telemetry-i-dont-want-to-improve-sage --batch-size 2 free.json -f proteins.fa -o ngfree NGN2_*.mzML
RAYON_NUM_THREADS=8 "$sagebin" --disable-telemetry-i-dont-want-to-improve-sage --batch-size 2 gel.json -f proteins.fa -o nggel NGN2_*.mzML
RAYON_NUM_THREADS=6 "$sagebin" --disable-telemetry-i-dont-want-to-improve-sage --batch-size 2 high.json -f proteins.fa -o soluble F7.mzML
cd "$report"
python3 summarize.py "$W" ngout ngfree nggel soluble
python3 precursors.py "$W"
python3 gel_tail.py "$W"
python3 check.py
```

## Measures

- Convert to the mzML open format. Retain only fragmentation spectra (MS2). Keep the default peak detection. The NGN2 conversion contained 193,596 records. One warning concerned scan 35855 in run 87927 with no peak values. The other five runs had no warnings. The raw study searched peptides up to 4,600 daltons. We allowed 500–5,500 daltons and 7–45 residues to keep complete A eligible. The preparation cut proteins with trypsin. Permit two missed cuts after K or R. See [settings](search.json).
- The first search uses the study assumption of an addition of 57.021464 daltons to each cysteine. The second uses free cysteine. The third tests 71.037114 instead. This last mass corresponds to a possible [reaction with acrylamide](https://pmc.ncbi.nlm.nih.gov/articles/PMC4959781/) during gel preparation. The [authors](https://pmc.ncbi.nlm.nih.gov/articles/PMC10198132/) used a gel. They did not establish this addition in the published search settings. All settings permit methionine oxidation and protein N-terminal acetylation. Each search treats cysteine uniformly. These results do not cover all chemical forms. The search of the verified adult liquid uses the study assumption of 57.021464 only.
- Search the precursor mass within 20 parts per million with zero to two isotope errors. Compare b and y ions, the charged pieces from the two ends. Allow 0.5 dalton for the lower resolution NGN2 fragments. Use 20 parts per million for the higher resolution adult brain data. A first place result is the highest scoring entry returned for a spectrum that Sage could score. The count of these entries can be lower than the number of spectra supplied. This is one group search per setting. Do not sum repeated attempts as independent observations.
- Retain first place target matches only when both Sage q values are at most 0.01. They estimate error for lists of spectra and peptides across the search. They do not estimate an individual probability or the error for new short proteins alone. Protein-level q values are not a filter here. Use the amino acid letters without modification symbols. Count a match inside the 42, 73 or 60 amino acid prediction even if the peptide is shared. Replace I by L for this comparison because the two residues have equal mass. Check entries against both predictions if a piece occurs in both. These overlapping counts cannot be added.
- For the control panel, require the whole fragment to occur in just one of the 20,417 reference entries, including at positions outside typical trypsin cuts. The [E085 control list](../amembrane/controls.csv) includes 149 membrane proteins of up to 100 amino acids and two soluble controls. For each control protein and run, report the number of distinct sequences after combining I and L and count accepted spectra. Pooled counts represent the union across runs for the setting. These hits do not establish whole-protein detection.
- The water-repelling score is the largest sum of the 19 Kyte–Doolittle values in a continuous window, multiplied by ten. Count distinct sequences with at least 19 standard amino acids. Report the primary score with the assigned spelling. For a conservative bound, count all I and L residues of A as L and all I and L in measured sequences as I. These give the lowest score for A and highest for the measured sequences for this ambiguity. The MIF column tracks the specific LLCGLLAER control fragment used in E101.
- Sage recorded a precursor charge range setting of two to four, a minimum of 15 peaks and at least four matched peaks. E101 and E102 used their own rules. The high charge candidates in E102 require direct review there. We used the program defaults for scoring and rescoring. Small numerical or rank differences are possible between runs. The saved tables record the counts from these runs.
- After the third search, count compatible precursor and modification pairs across NGN2 with the [E101 masses](../aneurons/targets.csv). Use the charge and selected m/z from each converted spectrum before Sage filtering. Allow zero, one or two extra isotope masses of 1.003354835 daltons and 20 parts per million. For the gel assumption change the addition per cysteine by 14.01565 daltons. The only new possible matches containing cysteine were in the end fragment of run 87922. Read its peak arrays and apply [the E101 scoring rules](../aneurons/model.py) with the new cysteine mass. Require at least five matched cuts and 15 percent of the intensity of the top 50 peaks. These exploratory checks reuse the same spectra and positive controls.

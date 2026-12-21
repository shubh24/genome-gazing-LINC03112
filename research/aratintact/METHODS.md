# E118 · Rat study methods

20 December 2026. Use Python 3.11 or later, curl and a separate scratch directory. Run from this folder. [Check the saved tables](check.py) with `python3 check.py`. To repeat the calculations use a separate checkout because recalculation replaces output tables.

## Public inputs

The [rat study](https://pmc.ncbi.nlm.nih.gov/articles/PMC5795397/) used liquid microjunction extraction (LHi) and parafilm-assisted microdissection (PH) on hippocampal tissue. The corresponding raw files have the names LHi.raw and PHi-10uL.raw. They differ in method. We do not know the number of different animals from these files. The tissue, preparation and samples differ from [the earlier ribosome data](../pause/report.md). The PRIDE study used its 2014 rat protein library for one search and Rnor 6.0 transcripts for its alternative protein search. We could not verify whether it included A as a target.

[Archive inventory](https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD005424/files?size=200) · [Selected files and archive SHA-1 digests](archive.csv) · [UCSC rn7 reference](https://api.genome.ucsc.edu/getData/sequence?genome=rn7;chrom=chr20;start=54422979;end=54423565)

The script verifies the SHA-256 of the 586-letter region from [E067](../animalstarts/sequences.csv). It uses the last 129 letters on the forward strand. It checks the translation against E067 and records the [sequence](reference.csv). The [mass table](../aintact/review.py) specifies neutral amino acid residue masses. Add one water molecule per complete chain, 42.010565 daltons for acetylation and 15.994915 for oxidation where applicable.

## Commands

```sh
w=$(mktemp -d)
python3 fetch.py "$w" small
python3 assignments.py "$w"
python3 alternative.py "$w"
python3 check.py
```

The small download includes two checked reader packages for the optional original data test below. To omit them, get only the PRIDE file list as PXD005424.json, the UCSC region as rn7.json and Result_files.zip. Save each in the same scratch folder. The ZIP verification uses the PRIDE SHA-1 digest. The JSON from UCSC has a variable retrieval timestamp. We verify the actual sequence. The [workbook reader](assignments.py) uses the Python standard library.

## How we counted assignments

Each workbook has a single sheet. Read all nonempty rows after the heading. Omit parenthesized numeric modification annotations from the amino acid string. Check the full sequence and longest contiguous match after making leucine and isoleucine equivalent. Count a mass match if the absolute difference between the observed mass and at least one prediction is at most 15 parts per million of the predicted mass. There was no isotope shift correction for the reported intact masses. Count all assignments, including duplicate sources. Separate the three alternative protein rows by file. See [all groups](assignments.csv) and [matching rows](matches.csv).

To select [controls](controls.csv), use the two main hippocampus workbooks. Retain rows with 35 through 49 amino acids. Accept no modification or one N-terminal acetyl group. Require an E value below 0.0001, consistent with the publication. Require agreement of our calculated control mass with the observed mass within 15 parts per million. Preserve all control assignments and group by sequence and modification for comparisons. Record numbers start at one after the heading. The [eligibility table](eligibility.csv) also lists excluded rows. Use the largest 19-position average of the Kyte and Doolittle scale to compare water-repelling segments. A higher score means a stronger tendency to avoid water. It does not establish a membrane location.

The [thymosin comparison](alternative.py) is exploratory. For each of the closest assignments to rat A, test all 946 nonempty contiguous subsequences of the reported 43-residue chain. Include another 43 forms that retain both the original start and its acetyl group. Use the same tolerance as above. Report the matching pieces separately. Two comparisons may use one measurement.

## Original instrument files

The [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC5795397/) describes a survey range of 800 to 2,000 mass units per charge. It reports fragmentation of ions above charge three or with no assigned charge. We included charges three to five for all four forms of A. The form with both proposed changes also falls within range at charge six. The paper describes reduction with dithiothreitol. We did not add a fixed chemical group to either cysteine. We used four possible chemical forms [listed here](targets.csv). The first mass peak uses the lightest common isotopes. To approximate the next two peaks we add 1.00335484 and 2.00670968 daltons to the neutral mass. Divide by charge. Then add 1.007276467 to account for the protons.

For Apple silicon use the two [E107 reader packages](../areader/METHODS.md). The script checks their digests before use. Use the full archive SHA-1 before reading each raw file. Partial downloads and results from files that fail verification are not usable. The following sequence reproduces a complete attempt. An interrupted transfer can resume from the same folder. It needs curl, tar, unzip, Python 3.11 or later and the downloaded runtime.

```sh
mkdir -p "$w/runtime" "$w/reader"
tar -xzf "$w/dotnet.tar.gz" -C "$w/runtime"
unzip -q "$w/reader.zip" -d "$w/reader"
python3 persistent.py "$w" L 5
python3 original.py "$w" LHi
python3 summarize.py LHi
python3 close.py "$w" LHi
python3 neighbors.py "$w" LHi
python3 persistent.py "$w" P 7
python3 original.py "$w" PH
python3 summarize.py PH
python3 close.py "$w" PH
python3 neighbors.py "$w" PH
python3 check.py
```

The original files have stable archive digests. The converted files record local paths. Their digests are specific to a conversion. They can differ when the path changes.

The two download scripts use the same 8,000,000-byte blocks. [fetch.py](fetch.py) uses curl. [persistent.py](persistent.py) can keep a connection for successive blocks. Both verify the file before use. Do not run both for the same byte range. [original.py](original.py) checks the archive digest and runs ThermoRawFileParser with its default peak detection and mzML output. A survey scan, or MS1, records the masses of ions before the instrument selects some for further measurement. A fragment scan, or MS2, records the smaller ions after breakage. We use positive peaks.

### Rule for an intact signal

For each form and charge, require a peak within 15 parts per million of each of the first three predicted isotope positions in the same survey. Record the nearest peak at each position. Record whether the preceding survey also passed. No intensity pattern or minimum signal height is required. This can miss a real peptide if the lightest peak is too weak. An unrelated set of peaks can also pass.

### Rule for fragment evidence

Test a spectrum if the instrument selected a range that included any of those three predicted positions. Use the recorded center and limits where available. Separately check a window extending 7.5 mass units per charge on each side of the center. Use these nominal limits if the record omits either limit. Also check if the reported charge agrees and the selected mass is within 15 parts per million of a predicted position. The selection window can contain many peptides.

Compare peaks with fragments from each end of the proposed chain. We used the [E103 rule](../aintactdev/METHODS.md). For each possible cut, calculate b ions from the start and y ions from the end. Include one and two charges. Assign individual peaks by increasing mass error with no repeated use of a peak. Count a cut once regardless of how many peaks support it. Require six distinct cuts, evidence for at least two from each direction and a cut within ten positions of each end. The tolerance is 0.05 mass units per charge, with a separate check at 0.01. Record how often a fragment result coincides with an isotope signal at the same charge and for the same chemical form in the preceding survey. Check the instrument scan ranges reported in the workbooks for the controls.

For each A or exploratory thymosin test that passes the fragment rule or has support from the survey, repeat the comparison with 999 rearrangements. Keep both ends, composition and the starting chemical change fixed. Count rearrangements with as many or more matched cuts. These counts are a check on the order of the amino acids. They do not estimate a rate of false discoveries for the experiment.

## Counts and competition

[Counts by form](original.py) can include the same scan under several chemical forms or charges. For each group, [summarize.py](summarize.py) counts each scan once for each criterion. A scan can appear in more than one group. Both 41-residue forms of thymosin share an initial mass. Their survey matches are the same observations. The earlier reported scan ranges are used only to check the known assignments.

After the first file gave a candidate at the edge of the isolation window, [close.py](close.py) checked how many predicted isotope peaks the stated selection interval included. A row overlaps if the workbook scan range includes the tested scan. We also count rows with a recorded selection center within 0.01 of that in the scan. The script compares the two thymosin predictions and unmodified A within the reported scan range at charge five. The instrument can select more than one molecule. The nominal selection bounds do not define an exact physical cutoff.

### Check for weak lightest peaks

This was an extra test after LHi. We specified it before we checked the PH spectra. [neighbors.py](neighbors.py) reads the same centroided measurements as the main analysis. Verify the raw file digest and the digest of the converted file from the same run. For each form and charge, check three consecutive peaks among the first six possible isotope positions. Use the same 15 parts per million tolerance. Consecutive surveys can use different isotope positions. Require agreement of form and charge. In the pair tables, each entry gives the isotope number, error in parts per million and instrument intensity. Zero indicates the lightest isotope.

Count each survey once per group. Count a pair at its second survey. Count each available fragment scan from that second survey until the next survey. Include a scan if the recorded bounds contain one or more of the six predicted peaks. Apply the same fragment rules. A pair table and a table of the tested fragment scans list only A. Repeat the survey check for four nearby masses. These comparison masses are the four predictions shifted by −0.40, −0.20, +0.20 or +0.40 dalton. Keep the same charges. The comparisons can contain real peptides. For example the −0.20 comparison almost coincides with the proposed short thymosin sequence. There is no fragment test for these offsets.

### Short membrane proteins

[UniProt](https://www.uniprot.org/) release 2026_04 contained 28 reviewed rat sequences of 30 through 60 amino acids in this search. A reviewed entry is one that UniProt curators have examined. We selected the nine entries with a transmembrane annotation. Such an annotation indicates a region that crosses a membrane. Some annotations rely on predictions. [The panel](membrane.csv) retains their sequences, accession numbers and first gene names. We added lengths and the highest 19-position water-repelling score. Sequence source is the [UniProt Consortium](https://www.uniprot.org/help/license). See the [selection script](membrane.py) for the full request and SHA-256 of the response. To repeat the search at the same release, run the following commands after the small download. The request points to the current release. If that has changed, use the saved panel for the raw comparisons.

```sh
url=$(python3 -c 'from membrane import URL; print(URL)')
curl -fsSL "$url" -D "$w/rat60.headers" -o "$w/rat60.tsv"
python3 membrane.py "$w" select
```

Three dates specify the source. The release date was 4 November 2026. The request was on 20 December 2026 in local time, 21 December in UTC. The script also screens all [study assignments](membrane_assignments.csv) for eight-residue matches and full chains with or without their first methionine. We treated leucine and isoleucine as equal in these comparisons. The assignments group called other includes all remaining brain regions.

After running the original instrument commands above, use the saved panel or the identical downloaded panel.

```sh
python3 membrane.py "$w" LHi
python3 membrane.py "$w" PH
python3 check.py
```

Each comparison uses the full reference chain with the first methionine. It tests the same four chemical states, charge range, initial isotope criterion and two fragment rules as for A. We included all charges of three or more in the instrument range. In the fragment tables we list only scans after a matching survey, with a selection window that touches a predicted peak. We checked 999 shuffles for each such main fragment pass. The counts use each scan once per gene. No tissue expression requirement was used. A sequence can differ from the mature form in the tissue, or the protein can be absent. These comparisons are separate from proteins already reported in the study.

### Check for accidental matches

Run the following checks after making the tables above.

```sh
python3 specificity.py "$w" LHi
python3 specificity.py "$w" PH
python3 spacing.py "$w"
python3 check.py
```

The [follow-up script](specificity.py) checks every A comparison with a matching survey, including additional scans from the extended rule. It also checks all scans in the main window test with a selected mass close to any of the three expected isotope peaks, regardless of recorded charge. For the two near-mass assignments, it checks both possible thymosin sequences and A. For controls, require the reported scan interval, survey support, selected mass and charge agreement. We also checked the missed 42-residue control at PH scan 6278. For the separate membrane comparisons, test all scans that matched the selected mass and charge or had at most five of 999 shuffles with at least as many main cuts.

Use the fragment test at 0.01 mass units per charge. Repeat it after retaining only the ten strongest peaks in each interval of 100 mass units per charge from zero. Each interval includes its lower bound. Break ties by higher mass. Count 999 shuffles for both tests. The random generator uses the same seed, 1180302, for each sequence. The additional filter was a response to crowded spectra. It can remove genuine signals. These tests do not determine a probability of identification.

The [spacing script](spacing.py) retains the positive survey peaks within 0.50 mass units per charge of 953.125593. It includes all nine PH scans that met the 15 parts per million selection test at this position for charge five. Seven form a cluster from scan 3480 to 3812. The other two are scans 7829 and 9088. The table marks which of the three predicted peaks each observation matches. The spacing comparison is descriptive. It cannot determine the charge of each peak.

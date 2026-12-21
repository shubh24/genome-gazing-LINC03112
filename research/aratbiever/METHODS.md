# E124 methods

20 December 2026. [Plan](PLAN.md) · [Report](README.md)

## Reproduction

Use Python 3.11 or later and curl. We used Python 3.13.5 on macOS. No additional packages are necessary. Use a clean checkout to rerun. The scripts replace the saved result tables. Access to individual spectra can change. Allow 1 GB of free space.

```sh
cd research/aratbiever
df -h /private/tmp
work=$(mktemp -d)
python3 -B fetch.py "$work" --member
python3 -B screen.py "$work"
python3 -B coverage.py
python3 -B retrieve.py "$work"
python3 -B fragment.py "$work"
python3 -B check.py
```

Use the last command alone to verify the saved results without a network connection. Keep the scratch directory outside Git. Delete it after verification.

## Study and samples

We checked [PRIDE project PXD016552](https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD016552), the [file list](https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD016552/files), [paper](https://doi.org/10.1126/science.aay4991), [author manuscript, page 33](https://pure.mpg.de/rest/items/item_3284257_2/component/file_3395128/content#page=33) and the deposited search settings. This paper provided [SRR9596299](https://www.ebi.ac.uk/ena/browser/view/SRR9596299) in [E072](../pause/report.md). We found no map from individual protein preparations to those ribosome samples. This is a separate measurement in the same study. We cannot establish whether both measurements used the same animals.

The project describes rat hippocampal CA1 tissue. The protocol mentions three samples of the neuropil and three technical runs per sample. Neuropil is the region with many cell extensions and synapses. The community sample table labels six groups of three runs. The deposited search file uses the corresponding 18 run names. We used all 18. We did not assign all runs to the neuropil, infer six animals or compare tissue compartments. [runs.csv](runs.csv) numbers the raw filenames in sorted order. The group and technical repeat columns come from the community table.

## Data access

The ZIP archive has 115,663,294 bytes. The 18 instrument files total 39,231,731,866 bytes. We skipped the instrument files. We used the entire evidence.txt member. After the original ZIP download stalled, we resumed partial byte ranges. The [EBI mirror](https://ftp.ebi.ac.uk/pride-archive/2020/01/PXD016552/MaxQuant_Output.zip) supplied 1,440,650 bytes. These included 23,690 bytes that agreed with the first server. The remaining bytes for evidence.txt came from the original site.

- [fetch.py](fetch.py) obtains the project records and the two settings files. Use its default mode for the full ZIP and its SHA-1 check. [recover.py](recover.py) contains the original retry routine for unfinished 4 MB ranges. The documented `--member` mode uses [evidence.py](evidence.py) to resume the first ZIP member. It permits either server. It verifies the local ZIP header, compressed length, end of the compressed stream, expanded length and CRC32. The [ZIP SHA-1](archive.csv) is the source value. We did not verify the SHA-1 of the entire ZIP. We verified CRC32 for the complete member and recorded a local [SHA-256](sources.csv).
- [evidence.txt](archive.csv) contains assigned peptide observations and scan references. The next two local ZIP headers identified parameters.txt and proteinGroups_MBR_iBAQ.txt. We had no table with all unassigned scans. The raw files require a separate search.
- The study used MaxQuant 1.6.2.2. It searched 36,080 rat UniProtKB entries from 21 December 2017 and common contaminants. The original sequence library was unavailable. We cannot assume A was in it. The study used a 1 percent false discovery rate for peptide and protein assignments. That rate does not apply to our extra comparisons. We used the evidence table before the paper's additional protein group filters for replication.

## Target and eligibility

We used the [E067 prediction](../animalstarts/sequences.csv) on rn7, chromosome 20, positions 54,423,437 to 54,423,565 inclusive on the plus strand. [E119](../aratpieces/survey.py) checked the interval and translation. [screen.py](screen.py) rechecks the stored prediction, 36 of 42 amino acids shared with the human sequence, and the [E119 masses](../aratpieces/masses.csv).

The search allowed Trypsin/P digestion and at most two missed cuts. It required at least seven amino acids and at most 4,600 daltons (Da). A dalton is a unit of molecular mass. The study added a carbamidomethyl group to cysteine and allowed oxidation on methionine and acetylation at the protein start. We used the same conditions for three expected pieces and two longer products of one missed cut. We included all applicable combinations, for 11 forms. The uncut chain exceeds the mass limit. [coverage.py](coverage.py) calculates the [eligible forms](eligibility.csv) and compares the measurements with [E119 assignments](../aratpieces/alternatives.csv).

The study selected ions in the range 350–1,400 mass units per charge (m/z) with charges 2 through 5. All 11 forms have a permitted charge. This does not guarantee recovery. The middle piece has many amino acids that avoid water. Some assignments have charge 1 or 6. [charges.csv](charges.csv) documents this discrepancy. We kept all charges in sequence counts and [masses.csv](masses.csv). We restricted the main [selected mass comparisons](isotopes.csv) and spectrum selection to charges 2–5.

## Table counts and candidate selection

1. Exclude rows marked Reverse, then Potential contaminant. Require a positive MS/MS count, a scan number and an MS/MS m/z for the direct group. These rows can include multiple measurements or secondary assignments. The other usable rows are MULTI-MATCH. The software transferred these assignments from other runs. A transfer has no direct fragment scan in that row.
2. Compare every distinct assigned sequence to all five target pieces. Also look for eight consecutive amino acids anywhere in rat A. Count leucine (L) and isoleucine (I) as equal because they have the same mass. [assigned.csv](assigned.csv) describes the two groups separately. They can share sequences.
3. Compare the assignment's calculated `Mass` to each target. Separately, for a direct row calculate the selected mass as `(MS/MS m/z − proton mass) × charge`. Use 4.5 parts per million (ppm) as the main tolerance and 5 ppm for comparison with E119. This measurement describes the ion selected for fragmentation. It can differ from the calibrated mass of the best assignment.
4. The main result uses zero isotope adjustment. A heavier isotope can shift an observed mass. As secondary checks, allow steps of 1.00335484 Da in either direction, up to two steps. [hits.csv](hits.csv) keeps candidate rows. Its selected error uses the closest step. [isotopes.csv](isotopes.csv) separates the results. [masses.csv](masses.csv) and [runs.csv](runs.csv) include all steps. These are overlapping comparisons. Do not add them.
5. [selection.csv](selection.csv) lists distinct runs and scan numbers. Give priority to an exact sequence, then an unshifted measured match, an assignment mass match, fewer isotope steps, smaller residual error and higher study score. Use one per assigned sequence and target form before additional runs or repeated examples. This selected one of each of 23 alternatives from the unchanged mass comparison and seven with an isotope step. We also selected the highest scoring unmodified MULTI-MSMS assignment of 8–15 residues per [control](controls.csv), when available. A listed protein accession does not guarantee that the piece uniquely identifies that protein.

## Individual spectra

[retrieve.py](retrieve.py) requests the full record from [PRIDE PROXI](https://www.ebi.ac.uk/pride/proxi/archive/v0.1/spectra). It uses the project, the raw filename without its extension and the MS/MS scan number. It makes at most two requests per scan, each with a 23 second limit. It requires the same identifier, a readable record and equal numbers of masses and intensities. [available.csv](available.csv) keeps failures. Curl code 28 means a timeout. An earlier access check with a single scan from the incomplete table also timed out. We excluded that pilot from all counts.

[fragment.py](fragment.py) requires a fragment scan at level 2. It compares the charge and m/z with the study table. A charge mismatch or m/z difference above 0.025 prevents a positive flag. We report the difference in seconds between scan time and table retention time. An instrument can take a scan before or after the maximum intensity of a peptide. We did not use this difference to filter results. The paper states HCD fragmentation. The [recorded filter strings](spectra.csv) give the instrument's label. The reported ion trap fragment window of 0.5 Da applies to this exploratory comparison.

Use the 50 strongest positive peaks. Compare the predicted masses of fragments from each end of the sequence. These are b and y ions. Use charge 1 and, for a precursor of charge 3 or more, also charge 2. At each position, count the closest unused peak within the window. Count distinct positions and the fraction of selected peak intensity explained. Add that fraction to the fraction of possible positions covered. This sum is a comparison score. Repeat with 100 peaks at 0.5 Da and 50 at 0.25 Da.

The main comparison requires at least five positions, at least 60 percent coverage and at least 15 percent of selected intensity. A candidate for A must also have ions from both ends and a mass error within 5 ppm after the allowed isotope adjustment. It must beat the assigned sequence and all 499 alternative orders of the same residues. We keep both end residues fixed and use a deterministic seed. [scores.csv](scores.csv) records the results and [summary.csv](summary.csv) groups them. This limited check does not estimate a false discovery rate.

## Pause record

The user paused the rat search on 20 December 2026. The saved table results and fragment comparisons predate the pause. We stopped the three active requests. We made no further requests. The commands above document the original procedure. Only the offline check is necessary to inspect the saved results.

The worker printed the results for indices 0–18 in order. We copied those outcomes into [available.csv](available.csv) after stopping it. Index 12 returned HTTP 500. Fifteen requests ended with curl code 28. Indices 19–21 were in progress. Indices 22–34 did not start. A blank in the ok field means there was no completed response. Only indices 3, 6 and 10 had measured peaks. We verified their checksums against the saved spectrum records before removing scratch data. The additional program settings for 100 peaks and the smaller window use the same three spectra. They are sensitivity checks on the same material.

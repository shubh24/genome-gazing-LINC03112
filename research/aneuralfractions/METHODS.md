# Methods for E106

20 December 2026. [Question and decision rules](PLAN.md) · [Findings](README.md).

## Samples and sources

The [paper](https://doi.org/10.1007/s00401-023-02611-y) describes spinal motor neurons grown for 42 days from human induced pluripotent stem cells. These stem cells can produce many cell types. The study includes eight lines with inherited forms of ALS and four comparison lines. ALS is a disease that damages motor neurons. Pool the lines for this check. Do not compare diagnoses.

The S1 lysate contains cell material after removal of nuclei and debris. The P2 pellet contains material from nerve endings and their contacts. Both sides of a synapse contribute. Mass spectrometry does not separate the soluble and insoluble parts of P2 in these data.

Use [PXD041543](https://www.ebi.ac.uk/pride/archive/projects/PXD041543), only the [final MaxQuant 1.6.14.0 search](https://ftp.pride.ebi.ac.uk/pride/data/archive/2023/07/PXD041543/search_1_6_14_0.zip). Each of 12 cell lines has two lysate runs and two synaptic runs. The experiment names end in Ly and Sy, respectively. The summary and peptide columns agree. Do not treat the 48 runs as 48 independent lines.

Read specific byte ranges in the ZIP archive. Check the size and CRC of each extracted file. Stream the scan list to limit disk use. [Inputs](sources.csv) and [scan table](scan_source.csv) give the SHA-256 digests. The FASTA name in the search parameters indicates 7 October 2020. The article describes a human database from 11 December 2019. We did not retrieve the exact original FASTA. The reference checks below cannot establish what that file contained.

## Reported peptides and controls

Use [peptides.py](peptides.py). Check all sequences for A. Treat isoleucine and leucine as equivalent because their masses are equal. Count matches to the three tryptic pieces, the two adjacent pairs, all of A and any reported substring of at least seven amino acids. Trypsin cuts proteins into pieces after certain amino acids.

For direct evidence, exclude reverse matches, contaminants, missing protein assignments and reverse leading proteins. Require at least seven amino acids and at least one tandem scan. Require the explicit identification type `By MS/MS` in a fraction. A match transferred from another run does not qualify. Count distinct sequences after combining isoleucine and leucine.

Reuse the [E084](../acontrols/README.md) control panel and references. The 207 controls have protein evidence, zero or one membrane segment and an exact match to one GENCODE v21 gene. Brain RNA in the independent tissue atlas reaches at least one normalized transcript per million in a tested region. The soluble subset is part of the group with no annotated membrane segment. It has a nuclear or cytosolic annotation and no membrane annotation in its location field. A missing membrane annotation alone does not establish solubility.

For each observed sequence, require a single owner in the reviewed human UniProt reference, including isoforms. For the E084 panel also require a single GENCODE v21 gene with the same gene identifier. For seven additional markers require only the UniProt test. Flag E084 fragments that cover at least seven positions of an annotated membrane segment. Count proteins with at least one and at least two different fragments per fraction. E084 also required two scans across the study.

Divide each positive direct peptide intensity by the sum of all direct positive peptide intensities in that line and fraction. For a shared peptide calculate log base 2 of the synaptic value divided by the lysate value. Take the median across peptides in each line and then the median across lines. Give each line equal weight. Leave unmatched data out. An increase of one unit represents twice the relative signal.

## Measured precursor masses

Use [precursor.py](precursor.py) and [expected masses](forms.csv). A precursor is an ion before the instrument breaks it into smaller ions. Include all scans in `msmsScans.txt`, even if the original database search supplied no accepted sequence. Check scan order, counts by file, experiment labels, fragmentation and analyzer. Require finite mass and known charge. Subtract the proton mass from the measured mass-to-charge ratio. Multiply by the charge. Require agreement with the reported neutral mass within 0.0001 dalton.

Model the three tryptic fragments and two products with one missed cut. The intact mass exceeds the search limit of 4,600 daltons. The study used Trypsin/P. The two cuts in A are identical under both common trypsin rules. Apply fixed carbamidomethylation to cysteine. Include methionine oxidation and acetylation of the protein start as options. These give 11 forms of A fragments. Test five parts per million of predicted mass. Also check a wider interval of 20 parts per million. Use MaxQuant's monoisotopic mass. A different isotope choice can affect the result.

Use the scan's `Identified` flag. A minus sign can coexist with a suggested sequence or a reverse match. Count these as unassigned. For accepted sequences require agreement of the sequence and the two variable modifications. Include five known fragments of four membrane proteins recovered in this table. Two fragments overlap the membrane segment of NDUFB1 or TOMM5. These selected positives check execution. They cannot measure the probability of detecting A.

## Fragment spectra

Use [retrieve.py](retrieve.py) to request [PRIDE PROXI spectra](https://www.ebi.ac.uk/pride/proxi/archive/v0.1/spectra) by project, raw file and scan number. Check the returned spectrum identifier and number of peaks. Request all 120 unassigned scans, seven positive controls and eight scans assigned to other sequences. Choose the smallest absolute mass error per control and fraction, and per A mass form and fraction for the alternate assignments. A separate extension includes four extra candidates that contain more than the start in the wider interval. The selection uses raw file names in temporary storage only. [Checksums](spectra.csv) refer to individual response bytes.

Use [fragments.py](fragments.py) to compare measured peaks with predicted b and y ions. These ions retain the start or end of a peptide after a break. Test charge one and, for precursors of charge at least three, charge two. Use the MaxQuant charge. Also report the instrument charge and the difference between selected and assigned mass-to-charge ratios. They can differ when several ions enter together or software revises an isotope or charge. A discrepancy reduces confidence in a match from mass alone.

Count each peptide bond once when at least one corresponding peak is within 20 parts per million. Keep peaks at least 1% of the largest peak. Repeat at 0.1%. Require at least four bonds and half the possible bonds. Require more matches than every one of 99 rearrangements that preserve both ends. Use all distinct rearrangements if fewer exist. The script fixes the random seed from the sequence. For eight selected alternate assignments also score the authors' sequence. This screen has no validated error rate. The original search error rate does not apply here.

## Reproduce

Run the commands in this directory. We used Python 3.13.5, its standard library and curl 8.7.1. Reserve approximately 850 MB for temporary files. The scripts overwrite local result tables. Use a fresh checkout for comparisons. The UniProt endpoints can change. The scripts check their digests against E084.

```sh
work=$(mktemp -d)
python3 fetch.py "$work" --scans
python3 peptides.py "$work"
python3 precursor.py "$work"
python3 retrieve.py "$work"
python3 retrieve.py "$work" --wide
python3 fragments.py "$work"
python3 check.py
```

Repeat the retrieval commands if requested spectra remain unavailable. The last check uses only the saved counts. Keep the temporary folder outside the repository. Remove downloads after verification.

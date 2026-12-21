# Human brain protein search in PXD000437

## Question and sample source

Does the deposited human brain protein experiment contain fragments of the 42-amino-acid product predicted from LINC03112? Would they occur more often in the FE65 preparations than in the control preparations? We also looked for TUNAR fragments. We used known fragments of the calcium pump SERCA2 to check our method.

The [original paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC3916648/) describes tissue from the occipital cortex of **one person**. The researchers divided one extract into six portions. FE65 was the bait in three. A bait protein helps to collect proteins from a mixture. The control bait in the other three was the secreted part of APP. The researchers separated proteins by size and cut each lane of the gel into ten pieces. The 60 files are fractions of six preparations. The three replicate numbers on each side do not identify three independent people.

This study did not collect proteins directly with SERCA2. It also did not measure the rate at which SERCA2 pumps calcium. A peptide that remains with FE65 could interact with FE65, SERCA2 or something else. A peptide that binds SERCA2 in a living cell could be absent from an FE65 preparation.

## Data and reference

[PRIDE PXD000437](https://www.ebi.ac.uk/pride/archive/projects/PXD000437) provides [the original files](https://ftp.pride.ebi.ac.uk/pride/data/archive/2016/05/PXD000437/). We used the 60 original MGF files. Each MGF file contains lists of the ion masses and intensities from individual measurements. The study team prepared the lists from raw instrument data. We did not convert the instrument files again. We also used the ten peptide reports, the authors' workbook and the community sample table.

- [files.csv](files.csv) gives file sizes, archive checksums and URLs. The DAT search results are listed for identification. The download skips DAT files.
- [study.csv](study.csv) gives the two metadata files. The archive provided a SHA-1 checksum for the workbook. The community table had no checksum in the archive metadata. We computed its SHA-1 locally.
- [samples.csv](samples.csv) uses the bait, preparation and fraction labels from the community table. The community table is a later annotation. [workbook.csv](workbook.csv) records the SERCA2 count from row 44 in the first sheet of Liste_counts.xlsx. We took a blank count as zero. The ratio and t test columns are from the workbook. They do not support a population estimate across donors.
- [reports.csv](reports.csv) gives row counts from all ten reports. [published.csv](published.csv) gives the assignments to UniProt P16615 before the final protein count filter. We checked for exact sequence matches to the three LINC03112 and two full TUNAR fragments, allowing exchange of leucine and isoleucine. These amino acids have the same mass. The original database search could only find sequences in the library used at that time.

## Search rules

[scan.py](scan.py) checks the byte count and SHA-1 before each new search. It checks the number of opening and closing spectrum markers. A spectrum shows ion intensity at each mass-to-charge ratio. We use the deposited charge of the intact peptide and its mass-to-charge ratio. We exclude a spectrum with no readable charge or charge below two.

The primary screen follows the earlier SERCA2 side analysis. We tested all three fragments from the predicted LINC03112 product after cleavage by trypsin. We also tested two fragments of [human TUNAR, A0A1B0GTB2](https://www.uniprot.org/uniprotkb/A0A1B0GTB2/entry) and its first fragment without the initial methionine. Shorter TUNAR fragments give too few cleavage points for this test. We used the nine sequences assigned to the calcium pump in the original reports as positive controls. Some are shared with other proteins. One peptide each from FE65, APP and actin serves as a further check. We selected controls from the study's own lists. They do not give an independent estimate of sensitivity.

- We used the mass of the most common isotope of each atom. We tested isotope offsets of 0, 1 and 2. Masses could differ by up to 25 parts per million. We included modified and unmodified cysteine and methionine. The mass increases are 57.021464 and 15.994915 daltons. For the proposed starting ends of LINC03112 and TUNAR we also allowed acetylation, an increase of 42.010565 daltons.
- We selected the 50 most intense peaks in each candidate spectrum. We checked the fragments expected after a break at each position in the sequence. We used b and y ions. These are charged fragments from the two ends. A fragment could have charge one, or two if the intact peptide had a charge of at least three. The mass-to-charge tolerance was 0.30. Each peak counts once.
- We required evidence for at least five break positions and at least 60% of all possible breaks. The matched peaks had to account for at least 15% of the total intensity of the selected peaks. The score adds the fraction of supported breaks and the fraction of supported intensity.
- We kept the last residue fixed and shuffled the other residue masses 499 times. The tail fraction is one plus the number of shuffled scores at least as high as the observed score, divided by 500. We required a fraction of 0.01 or less. This is a screening rule. It does not control the false discovery rate over the complete search.
- A second screen used the paper's tolerances of 10 parts per million for the intact peptide and 0.50 for the fragments. Our scoring rules differ from the original Mascot program. We did not test phosphorylation or missed trypsin cuts for the target peptides. These limits can cause missed detections.

[report.py](report.py) links peak lists to the peptide reports by matching charge and mass-to-charge ratio rounded to four decimal places. The DAT file with the most matches wins. [mapping.csv](mapping.csv) gives the second score for comparison. This is an inferred file link. The reported masses have fewer digits than the deposited spectra. For a known SERCA2 assignment, [calibration.csv](calibration.csv) uses the nearest matching candidate of the same sequence and charge within 0.0002 in that file. It gives the number of nearby candidates. A rounded mass can match multiple spectra. These links are estimates, especially for short sequences.

[compete.py](compete.py) checks every LINC03112, TUNAR or SERCA2 match that passes either screen. It uses 42,545 reviewed human protein sequences including isoforms from UniProt. It tests fragments of 6 to 32 residues after trypsin cleavage. It allows up to two missed cuts, all or no cysteine modifications, and at most one oxidized methionine. It skips the same sequence after treating leucine and isoleucine as equivalent. The comparison uses the same mass and fragment tolerances as the corresponding screen. The library omits many possible modifications and contaminants. A higher score than every tested competitor does not establish a protein identification.

### Protein size check

[sizecheck.py](sizecheck.py) looks up each distinct accession label in the ten reports using the same UniProt file as the competition test. [size.csv](size.csv) counts the reference lengths. We did not try to resolve outdated accessions or strip possible decoy prefixes. We used the length of the full reference entry, which can exceed the length of the final product. A sequence absent from the original database could not receive an assignment there. The observed minimum length is not a detection threshold.

## Reproduction

Use Python 3.11 or later with assertions enabled, curl and 12 GB of free disk space. Start in this directory. Keep the download directory outside Git. The programs replace their CSV outputs. Use a new work directory to avoid reuse of a previous scan.

```sh
work=$(mktemp -d)
python3 fetch.py "$work"
python3 sample.py "$work"
python3 scan.py "$work"
python3 report.py "$work"
python3 ../peptide/restore.py --reference-only
python3 compete.py "$work" ../peptide/human.fasta.gz
python3 sizecheck.py "$work" ../peptide/human.fasta.gz
```

The exact SHA-256 of the compressed human reference is `4d15a4f2c5ed0eba1fa20b82ed4dcbcb7891510ff22bb874cbf51204311e1ece`. The UniProt source can change. The competition code stops if the checksum differs. The original run reused this reference from earlier work. It scanned files as they arrived. The optional `--watch` argument to scan.py enables this mode. Some connections failed on the first attempt. The download used retries and a second queue for larger files. Only complete files with matching checksums entered the scan.

## Additional checks

A parallel study found a longer candidate from the start of TUNAR. It includes an extra section because trypsin did not cut at one of the expected positions. We therefore ran [a separate search](tunar_extra.py) for MVITSENDEDRGGQEK. The search allowed methionine oxidation and acetylation at the start, separately and together. It used the same two scoring rules. [The extra results](tunar_extra.csv) are separate from the original table.

```sh
python3 tunar_extra.py "$work"
```



For some interrupted transfers the server inserted an XML error message inside a peak list. A resumed download could then have the expected file size and a wrong checksum. [The repair script](repair.py) locates each error message and downloads the affected range of bytes from the same archive. It accepts the result only when the complete file matches the original archive checksum. The download script applies this rule after a checksum failure. Repeating the download from scratch is another option.

## Review of the short TUNAR candidate

The spectrum from OVII03997, scan 3760, prompted an extra check. The query was VITSENDEDR with acetylation at the start. This form assumes removal of the first methionine of the reference sequence. The peak list reports charge three and a precursor mass-to-charge ratio of 407.85623. The assignment requires a two-isotope adjustment. The query did not match a reported assignment in F015106 at the same precursor charge and within 0.0002 in mass-to-charge ratio.

[Candidate checks](candidate.py) reproduce [the matched fragments](ions.csv) and [the tolerance comparison](tolerance.csv). The [maximum scores](shuffle_maxima.csv) compare the actual sequence in row zero with 499 distinct shuffled versions. We fixed the final arginine, shuffled the remaining residues and applied acetylation only at the start when required. For each sequence we kept the largest score across all spectra that matched the mass criteria for this short peptide. The second maximum uses only scores that passed the intensity and break requirements. The primary screening test shuffled residue masses directly. The extra check keeps the location of the acetyl group fixed and tests the effect of examining many spectra. It does not correct for testing different peptides, instruments or studies. The [additional protein comparison](../sercacheck/brain.md) tests a larger set of human fragments.

```sh
python3 candidate.py "$work"
```

We used HTTP ranges to complete some slow downloads. For some files an independent transfer reached the same file while it was in progress. Only the completed file with a matching checksum entered the scan. No spectrum from an unfinished transfer entered the analysis.

The [matched control check](controls.py) repeats the fragment tolerance series on the SERCA2 candidates that passed the primary protein comparison. The [control results](control_tolerance.csv) help compare the sensitivity of the TUNAR match with that of stronger spectra from the same instrument. The selected spectra already passed at 0.30. This comparison cannot estimate sensitivity for the whole experiment.

```sh
python3 controls.py "$work"
python3 check.py
```

The last command [checks saved tables](check.py) without a network connection.

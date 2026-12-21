# Can the search find TUNAR?

**The software can recognize ideal TUNAR patterns. We still need a sample with a verified TUNAR signal to test detection in real material.** We checked three different questions.

| Test | Result | Meaning |
|---|---|---|
| Computer model of TUNAR fragments | 7 of 7 patterns passed | The scoring rules can recognize ideal patterns. |
| Real measurements that a database search assigned to TUNAR | 0 of 7 passed | The original assignments also had poor scores. |
| Real measurements of other peptides with strong database support | 90 of 109 passed | The same rules recover many good signals from this file. |

A spectrum records the masses and intensities of fragments. A match to the mass of the original peptide alone does not identify it. We also need the right pattern of fragments.

## What counts as a positive control?

A positive control requires independent evidence that the sample contains the target. [The neural study](https://pmc.ncbi.nlm.nih.gov/articles/PMC8758570/) used antibodies to detect the mouse protein. It reported an interaction with SERCA2. [The pancreatic study](https://pmc.ncbi.nlm.nih.gov/articles/PMC8416971/) used tagged BNLN, another name for TUNAR. It reported SERCA3 in a search for associated proteins. Its [supplement, tables 1 and 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC8416971.1/mmc1.pdf) provides the human sequence and partner list. We found no reference spectrum for TUNAR in those reports. An antibody result cannot establish that the mass spectrometer recorded a usable signal.

The [human reference](https://www.uniprot.org/uniprotkb/A0A1B0GTB2/entry) and [mouse reference](https://www.uniprot.org/uniprotkb/A0A1B0GQX2/entry) both have 48 amino acids in sequence version 2. Position 6 is E in humans and G in mice. We used the human sequence for the searches below. Standard complete cleavage by trypsin gives these four pieces.

```
MVITSENDEDR | GGQEK | ESK | EESVLAMLGIIGTILNLIVIIFVYIYTTL
```

Two pieces have fewer than seven amino acids. The last piece has 29 amino acids and many water-repelling residues. A search can miss this protein even when a cell makes it.

## A database entry can describe a prediction

The [PRIDE index](https://www.ebi.ac.uk/pride/ws/archive/v3/proteins/A0A1B0GTB2/datasets?size=100) pointed to [PXD050991](https://www.ebi.ac.uk/pride/archive/projects/PXD050991). The study examined human neurons made from stem cells. Its [data processing protocol](https://www.ebi.ac.uk/pride/ws/archive/v3/projects/PXD050991) specifies a computer model of human peptides. We found seven entries for six TUNAR sequences in the reference library. The model includes one sequence with two charge states. We found no TUNAR fragment in the 114,135 peptide result rows. None of the 9,502 protein groups listed TUNAR. A library entry cannot establish detection in these neurons.

In the seven library entries, the column named Masses duplicated the intensities to within 0.006. Treating it as mass gave no passing matches. We verified this problem in all seven records. We then calculated exact masses from the model's fragment labels and used its predicted intensities. All seven [ideal patterns](model.csv) passed. This test gives the program the expected masses by construction. It tests the software only. It omits background noise, sample preparation and selection by the instrument.

## What happened in real measurements?

We selected the first listed identification file from [PXD053100](https://www.ebi.ac.uk/pride/archive/projects/PXD053100). This study examined RNA-binding proteins in HEK293T cells. We used the control run `1_Ctrl_Lumos_NAQ448_J100_191127_1`. We checked all seven first-ranked assignments to TUNAR in the deposited MS-GF search file. All seven came from one peptide sequence. It included one site where trypsin did not cut. Each assignment included an oxidized first amino acid. Four also included an acetyl group. We allowed these changes because the assignments specified them.

The deposited spectrum q values ranged from 0.369 to 0.503. A q value estimates the false discovery rate for a set of accepted matches at that score threshold. We used 0.01 as the upper limit for well-supported controls. The seven assignments were weak even though the file marked them as passing its threshold. We checked each original spectrum. Each supported only three or four of 15 possible breaks. Nine were necessary. None passed.

For comparison, we selected the other first-ranked assignments in scans 1 through 45,000 with 16 amino acids and charge 2. This covers the same length, charge and scan interval as the candidates. We required spectrum and peptide q values of at most 0.01. We excluded decoy-only matches, modified peptides and sequences with cysteine. The 109 control spectra represent 77 distinct sequences. Their good prior scores favor easy detections. The controls differ from the modified TUNAR candidates. The result cannot give a sensitivity estimate for TUNAR or LINC03112. See [the recorded measurements and scores](observed.csv). The analysis covers one run and selected spectra. It does not test every possible TUNAR form.

## Scoring and additional checks

We reused the SERCA2 fragment score. We checked the charge and original mass against the measurement. The maximum error after zero to two isotope corrections was 8.845 parts per million. The limit was 25. We searched the strongest 50 peaks for b and y ions. These are fragments from either end. We allowed an error of 0.30 in mass divided by charge. The score adds the fraction of supported breaks to the fraction of matched intensity. We required at least five breaks, 60% of possible breaks and 15% of intensity. We compared passing scores with 499 random permutations of the residue masses. The final residue stayed fixed. We added one to the number of equal or higher scores and divided by 500. The upper limit was 0.01. This checks the scoring stage. It does not repeat a blind search or protein competition.

We also checked the [January 2026 Human PeptideAtlas](https://peptideatlas.org/builds/human/), the neuron peptide list and a second [MaxQuant result](https://www.ebi.ac.uk/pride/archive/projects/PXD069825). We counted different contiguous matches of 7 to 80 amino acids. We treated I and L as equivalent. We found no matches to TUNAR or the 42-amino-acid LINC03112 prediction A. Among 5,367,334 atlas records, we found nine different matches to phospholamban and none to sarcolipin. These are small membrane proteins. A short match need not be unique. The [coverage table](coverage.csv) includes three ATP synthase subunits and SERCA2. These are checks on the catalogs, independent of the scoring test.

## Repeat the checks

Use Python 3.11 or later, curl and 3 GB of free space. Start in this directory. The commands replace the output tables. [The manifest](files.csv) gives links, byte ranges and SHA-256 checksums. Ranges start at zero and exclude the end. The program checks ZIP member CRC values after decompression. We used the first 140 million bytes of the mzXML file. These bytes include all selected spectra. The search program checks each scan number, mass, charge and peak count.

```sh
work=$(mktemp -d)
python3 fetch.py "$work"
python3 ../peptide/restore.py --reference-only
cp ../peptide/human.fasta.gz "$work/"
python3 examine.py "$work"
python3 coverage.py "$work"
```

The human FASTA reference is the same file as in the [earlier peptide analysis](../peptide/report.md). The restore command checks its checksum and warns if UniProt has changed. The uncompressed tables and archive blocks stay outside Git. Run `python3 check.py` here to check the saved tables without downloads.

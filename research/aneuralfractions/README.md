# E106 · Can we find A in human motor neurons or their nerve endings?

20 December 2026. **We found no convincing fragment of A in this study.** The data show that the method can find some other very small membrane proteins. We still do not know whether A is present or where it goes.

## What the study separates

The [researchers](https://doi.org/10.1007/s00401-023-02611-y) grew human motor neurons for 42 days. For each of 12 cell lines they measured two samples. The lysate contains most cell material after removal of nuclei and debris. The second sample contains more material from synapses, where nerve cells make contact. The samples overlap. The experiment cannot separate all soluble material from all membranes.

The study used 48 mass spectrometry runs, two per line and sample type. We found 81,600 distinct peptide sequences with direct evidence in at least one sample. None matched a continuous part of A of seven or more amino acids. The original database could have missed A. We also tested the measured masses and fragment spectra.

## Did the method work for known proteins?

We reused the control list from [E084](../acontrols/README.md) on these new samples. Each count below requires one or more different sequences specific to that protein.

| Control group | Lysate | Synaptic sample |
|---|---:|---:|
| Single membrane segment, 30 to 60 amino acids | 3 of 14 | 5 of 14 |
| Same group, fragment covers part of the membrane segment | 0 of 14 | 2 of 14 |
| No annotated membrane segment, 30 to 60 amino acids | 4 of 14 | 3 of 14 |
| Narrower soluble subset of that group | 3 of 9 | 3 of 9 |

The synaptic sample added TOMM7 and PIGBOS1. Only TOMM5 and NDUFB1 yielded fragments that covered seven or more positions of their membrane segments. We did not find a specific fragment of pTUNAR, another small protein of interest. Protein abundance in these cells is unknown. Five of 14 is not a detection probability for A.

The relative signal for SNAP25 was higher in the synaptic sample in all 12 lines. VAMP2 showed the same direction in 10 of 12. SYP was inconclusive at six of 12. The cytosolic controls GAPDH and LDHA were lower in all 12. The calcium pump ATP2A2 was higher in all 12. This comparison cannot establish contact with A.

## What the measured masses show

A precursor mass is the mass of a peptide before fragmentation. Many sequences have the same mass within the instrument's precision. Of 6,283,876 scans, 3,145,230 had usable precursor masses and charges. The table counts scans within five parts per million of an expected mass for A.

| Predicted piece | Lysate | Synaptic sample | Assigned to another sequence | Unassigned |
|---|---:|---:|---:|---:|
| Start | 250 | 344 | 478 | 116 |
| Start plus middle | 3 | 1 | 0 | 4 |
| Middle, end or middle plus end | 0 | 0 | 0 | 0 |
| Total | 253 | 345 | 478 | 120 |

The first two columns divide the scans by sample. The last two columns divide the same scans by their original assignments. A scan is one measurement. Several scans can come from the same peptide.

## Did the fragments fit A?

PRIDE returned all 139 requested spectra. **None of the 120 unassigned scans passed for A.** A fragment spectrum shows where the peptide broke. At best the start matched four of nine possible break positions. Lowering the peak intensity threshold did not change the result. All seven selected positive controls passed. These controls came from four known membrane proteins.

The four longer candidates had a charge of seven in the processed table. The source spectra reported two or three. At most five of 33 possible break positions had matching peaks. The four spectra did not support the predicted sequence. Two known positive controls also had charge discrepancies. A discrepancy alone cannot rule out a sequence.

The original search assigned 478 matching masses to different sequences. We checked eight of these spectra, selected by mass accuracy. Seven passed our test for the original alternate sequence. The eighth, FDVINLAAEK, matched eight positions and tied one rearranged sequence. None of the eight passed for A.

Widening the mass interval to 20 parts per million gave 2,917 matches. Most were near a possible version of the start. Only four additional scans involved the middle. None passed the fragment test. Even this wider interval gave no match to the isolated end of A.

## Limits

The original database search can miss a peptide that its sequence list does not include. Our check of unassigned scans partly addresses this problem. It still depends on the instrument selecting an ion, a usable mass and charge, the predicted chemical forms and enough observable fragments. We did not test every possible modification or search for intact A here. The separate [intact search](../aprotein/README.md) used different human samples.

We cannot use the difference in the number of matching masses to locate A. A large fraction of these masses belongs to other peptides. A valid comparison first needs a sequence that identifies A in a sample.

[Plan](PLAN.md) · [Methods](METHODS.md) · [Control counts](summary.csv) · [Individual controls](controls.csv) · [Predicted pieces](target.csv) · [Scan counts](coverage.csv) · [Mass matches](mass.csv) · [Fragment results](screen.csv) · [Individual scores](scores.csv)

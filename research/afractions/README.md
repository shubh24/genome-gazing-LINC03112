# Can we identify A in paired human brain fractions?

20 December 2026 · [Plan](PLAN.md) · [Methods](METHODS.md) · [Offline check](check.py)

**We cannot tell if A collects in the membrane fraction.** A match to a mass can come from many peptides. We need the pattern of smaller fragments to identify the sequence.

We used [PXD027456](https://www.ebi.ac.uk/pride/archive/projects/PXD027456) again. [E085](../amembrane/README.md) checked the peptide names in the published results. Here we checked measured masses, including measurements without a peptide name. We also checked selected fragment spectra. These data come from human brain tissue after death. Many cell types are present. These samples do not show the stages of neuron development.

## What did we measure?

The [study team](https://doi.org/10.1093/braincomms/fcac103) separated each of ten brain samples into six pellets and a final liquid. A pellet contains membrane material and other structures. We compared pellet 3 (F3) with the final liquid (F7) from the same brain. We chose F3 because it had many small membrane proteins in E085.

| Result from the ten brains | F3 pellet | F7 liquid |
|---|---:|---:|
| Usable measurements | 535,312 | 517,385 |
| Mass matches for the first ten amino acids of A | 92 | 96 |
| Of these, the study assigned another sequence | 48 | 50 |
| Of these, the study found no sequence | 44 | 46 |
| Brains with an unassigned mass match | 10 | 10 |
| Mass matches for a known membrane protein, UQCR11 | 22 | 28 |
| Of these, the study identified UQCR11 | 8 | 0 |

**The control shows why mass counts can mislead us.** The liquid had more mass matches for UQCR11. But the study identified UQCR11 from the fragments in seven pellets and in none of the paired liquids. The counts of 44 and 46 cannot tell us where A is.

## Which parts of A could we test?

Across all 70 runs, 3,693,166 scans had a usable mass and charge. We counted 642 matches within five parts per million of a predicted mass of A. The study assigned another sequence to 335. It assigned no sequence to 307. The standard protein library did not include A in our reference check.

| Part of A | All mass matches | Unassigned |
|---|---:|---:|
| Start, amino acids 1–10 | 635 | 302 |
| Middle, 11–34 | 0 | 0 |
| End, 35–42 | 0 | 0 |
| Start and middle together, 1–34 | 5 | 5 |
| Middle and end together, 11–42 | 2 | 0 |

The study identified the short UQCR11 fragment 19 times. It missed a second UQCR11 fragment that spans most of its membrane segment. That piece has 24 amino acids, the same length as the middle of A. Failure to see the middle of A is weak evidence against A.

[Coverage](coverage.csv) · [Mass matches](precursors.csv) · [Paired counts](paired.csv) · [Individual forms](by_form.csv) · [Sequences and masses](forms.csv) · [Assigned alternatives](alternatives.csv)

## What do the fragments show?

We checked 95 of the 307 unassigned spectra. This includes all 90 start matches in F3 and F7, and all five longer start-and-middle matches. We also checked 11 start matches that the study assigned to other peptides in one pair of samples.

**None of these 106 spectra passed the fragment test for A.** For the short start, the best result matched three of nine possible cut positions. The main test requires six. The five longer spectra matched no cut positions out of 33 in the main test. The wider fragment check gave at most three.

The recorded precursor charge and mass agreed with the scan table in 89 of 106 candidates under our separate quality rule. In the 17 other spectra, the instrument and software may have selected different ions. The same negative result holds in the 89 with agreement.

We recovered 11 of 12 selected positive controls. These included all eight UQCR11 spectra, both LDHA spectra and one of two GAPDH spectra. One UQCR11 result had a precursor discrepancy. The missed GAPDH spectrum matched five of nine positions. It accounted for 14.81% of the intensity. The limits were six positions and 15%.

### Why a mass match can be misleading

One version of the A start carries an acetyl group and an extra oxygen. Its mass rounds to 1160.611110 Da. A fragment of actin, a common protein in cells, has the same mass at this precision. The study identified that actin sequence 183 times among the 642 possible A mass matches. Six reviewed human actin proteins share this piece. We cannot select one of the six from that sequence alone.

The main fragment test also favored that actin sequence in five unassigned scans. Only three had agreement on the precursor. None passed the wider fragment check for actin. These are possible alternatives. They do not establish five new identifications.

[Actin comparison](actin.csv) · [PRIDE records](proxi_sources.csv) · [Fragment results](proxi_scores.csv)

## What remains open?

This test cannot exclude a rare peptide or a peptide that breaks down quickly. A different study could test cells at the stage when RNA containing A increases. It would help to measure a second part of A and a control with a similar membrane segment. Even a sequence match in a pellet could not show insertion into a membrane or a function.

We checked a limited set of [other studies](study_leads.csv) for paired fractions in developing human neurons. We did not verify an exact match. We found [mouse neuron data](https://pmc.ncbi.nlm.nih.gov/articles/PMC5775508/) with paired measurements. The published table gives protein quantities. It cannot identify a new sequence. We did not test A in the mouse data.

[Search terms](queries.csv) · [Mouse sources](mouse_sources.csv)

## Did the local files agree with the archive?

One of two files passed the archive checksum. We read nine spectra directly from the verified F7 file. The numbers of peaks differed from the online records. The cut positions and pass decisions agreed. The seven A candidates failed and both controls passed.

**We excluded the local F3 file.** Its checksum differed from the archive value. We checked 55 areas of the file against separate transfers. All 55 agreed. This leaves the cause unresolved. The F3 counts above come from the verified scan table and the separate online spectra. We cannot claim a verified pair of complete local files.

[File checks](integrity.csv) · [Transfer checks](probes.csv) · [Local spectra](pair_scores.csv)

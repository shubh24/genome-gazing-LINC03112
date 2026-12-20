# Neuronal mass spectrometry screen

**No candidate for A or B passed the comparison against known human proteins.** The experiment cannot exclude either peptide.

I checked all 12 deposited mzXML files from [the human neuronal differentiation atlas](https://www.ebi.ac.uk/pride/archive/projects/PXD069736). The files cover 905,145 scans across all measurement levels. The screen used only MS2 fragmentation scans. The primary mass filter retained 26,028 scans across all targets and controls.

| Target | Mass-compatible spectrum and fragment pairs | Passed initial screen | Scored above competing known sequences |
|---|---:|---:|---:|
| A | 889 | 9 | 0 |
| B | 1,717 | 1 | 0 |

All five positive controls gave initial matches. Actin had 276, GAPDH had 174 and the three small ATP synthase subunits had 16, 5 and 5. The competition step applied to A and B only. These controls show that the screen can recover known signals. They cannot determine sensitivity to rare short peptides.

The best A result in file 1, scan 55,115, matched the predicted oxidized start fragment within 1.84 parts per million. Its score exceeded all 499 shuffled sequences. But a fragment from [P54619](https://www.uniprot.org/uniprotkb/P54619/entry) scored higher. It matched about 75% of the intensity in the strongest 50 peaks, compared with 60% for A. That same alternative also scored higher in two other scans. A shuffle screen alone would have been misleading.

All nine preliminary A matches came from its first fragment. In the narrower mass check there was only one candidate for the middle fragment and none for the end fragment. The samples at the three stages were combined before measurement. These results do not establish a difference between stages.

See [methods](methods.md), [file coverage](audit.csv), [alternative matches](competition.csv) and [the narrower mass check](screen_null.csv). The scores are exploratory. No study-wide error rate was estimated.

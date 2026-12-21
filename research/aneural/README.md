# Did a developing brain study have A on its search list?

20 December 2026 · [Plan](PLAN.md) · [Methods](METHODS.md) · [Search results](matches.csv)

**All three protein search lists lacked A.** A missing result in this study cannot tell us if a neuron makes A.

[Duffy and colleagues](https://pmc.ncbi.nlm.nih.gov/articles/PMC10198132/) used mass spectrometry to look for small proteins. This method measures masses of molecules and their fragments. The team compared those measurements with lists of possible proteins. We checked their [three lists](https://www.ebi.ac.uk/pride/archive/projects/PXD035950) against their [published protein assignments](https://static-content.springer.com/esm/art%3A10.1038%2Fs41593-022-01164-9/MediaObjects/41593_2022_1164_MOESM3_ESM.xlsx).

| Source | Possible proteins on the list | Reported assignments | Assignments matched to the list by ID and sequence | Full A or a full expected fragment |
|---|---:|---:|---:|---:|
| Prenatal brain | 98,410 | 1,007 | 1,007 | 0 |
| Adult brain | 53,326 | 912 | 912 | 0 |
| Human neurons grown in culture | 84,450 | 1,008 | 1,008 | 0 |

A could specify 42 amino acids. The three expected pieces from standard cutting have lengths of 10, 24 and 8. All exceed the study minimum of seven. None appears in any of these lists. This also held when we treated two amino acids of the same mass as interchangeable.

The authors also reported 3,331 assignments from a second analysis of earlier adult data. One [seven-letter match](short_match.csv) came from a much longer protein on chromosome 11. It uses the interchangeable letters. The table gives the assigned protein sequence. It cannot show whether the instrument measured those particular seven letters.

## Could the same study identify similar short sequences?

We counted [assigned sequences of 32–52 amino acids](controls.csv). The prenatal table contained 13, the adult table six and the neuron table 32. None had a 19-letter region that avoids water as strongly as the predicted middle of A. In fact, none of the short sequences on the three search lists reached the A score.

We also tried a less strict threshold after inspecting the results. The three lists included 103, 34 and 100 short sequences above or at this threshold. None appeared in its corresponding results. The body may never produce many predictions. These counts cannot measure how often an instrument misses a real protein.

The 48 amino acids of [pTUNAR](../tunar/README.md) occur in the neuron search list only inside a 108-amino-acid prediction. It has 60 extra letters before the expected start. This entry was absent from the reported assignments. It supplies no direct positive control for A.

## What we learned

The study used the same publication as the [human ribosome analysis](../initiation/README.md). It measured a different property. This check also differs from the [earlier neural screen](../spectra/report.md), which tested recorded signals in a different study.

A new search would need to include A explicitly and compare it against alternative proteins in the original measurements. Our test checked the published assignments and search lists. We did not test the raw spectra. A match to an internal piece alone would not establish that a complete chain survives release.

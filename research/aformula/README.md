# E110 · Why the mass of the A start can match actin exactly

**A scale alone cannot tell these two pieces apart.** The first ten amino acids of A can carry two chemical changes. Together they give this piece the same number of atoms of each element as an unchanged 11-amino-acid piece of actin. The atoms connect in different ways. A more accurate mass measurement cannot solve this problem.

A third sequence has a slightly different mass. The earlier search accepted differences of up to 5 parts per million (ppm). All three fit that range.

![A and actin give the same signal for the final K. They give different signals for the last three letters.](cuts.svg)

The figure uses [E102 spectrum index 5](../afractions/proxi_scores.csv) for the observed counts. A spectrum records signals from charged pieces. The numbers in the two white panels are predictions.

## Count the atoms

One dalton (Da) is a unit of mass. We calculated the mass before adding any charge. Each row refers to a separate peptide.

| Peptide | Changes | Formula | Mass in Da |
|---|---|---|---:|
| MQSLISPVTK (A start) | None | C48H86N12O15S | 1102.6056313 |
| Same | Acetyl at the start | C50H88N12O16S | 1144.6161960 |
| Same | Oxygen at methionine | C48H86N12O16S | 1118.6005459 |
| Same | Both | C50H88N12O17S | **1160.6111106** |
| EITALAPSTMK (actin) | None | C50H88N12O17S | **1160.6111106** |
| ELLAVPDNYK | None | C53H84N12O17 | 1160.6077393 |

[Acetylation](https://www.unimod.org/modifications_view.php?editid1=1) adds C2H2O. [Oxidation](https://www.unimod.org/modifications_view.php?editid1=35) adds O. This supplies exactly the C2H2O2 difference between A and actin. The third peptide has three more carbon atoms, four fewer hydrogen atoms and one fewer sulfur atom. Its mass is 0.0033713 Da lower (2.905 ppm). At charge 2 the three predicted mass-to-charge ratios are 581.3128318, 581.3128318 and 581.3111461.

[All ten forms](precursors.csv) include changes on the competitors as arithmetic controls. We only apply methionine oxidation to sequences with methionine. We have no evidence here that A has either change.

## Compare the pieces after a break

A b ion is a charged piece from the start. A y ion comes from the end. The number counts amino acids in the piece. Examples below use one positive charge and show mass divided by charge.

| Ion | A with both changes | Actin | ELLAVPDNYK |
|---|---:|---:|---:|
| y1 | 147.1128 | 147.1128 | 147.1128 |
| y2 | 248.1605 | 278.1533 | 310.1761 |
| y3 | 347.2289 | 379.2010 | 424.2191 |
| y4 | 444.2817 | 466.2330 | 539.2460 |
| b2 | 318.1118 | 243.1339 | 243.1339 |
| b3 | 405.1438 | 344.1816 | 356.2180 |

All three end with lysine (K). A break immediately before it gives the same y1 and nearly identical complementary pieces. Discard y1 and A b9 for this comparison. Of 18 simple A ions per charge, 16 separate A from both alternatives. An additional check allows each fragment to lose water or ammonia. Discard A b6 too. It lies within 20 ppm of the third sequence's y6 after ammonia loss. **This leaves 15 predictions per charge across eight of nine breaks.** Both charges give the same count. They do not give independent evidence for each break.

Oxidized methionine can [lose CH3SOH](https://pubmed.ncbi.nlm.nih.gov/15359728/). This reduces mass by 63.998286 Da. A contains that methionine at its start. Each of the nine b ions can retain it before this loss. No y ion contains it. All nine calculated loss products per charge separate from the two alternatives here. A loss can support the presence of oxidized methionine. Other peptides can also contain it. The experiment may miss this loss.

## Compare with the earlier measurements

[Brain fractions, E102](../afractions/README.md) and [motor neuron fractions, E106](../aneuralfractions/README.md) used the same A sequence. The [earlier mass calculation](../afractions/actin.csv) differed between A and actin by 0.000000030 Da. The rounded residue masses in that calculation explain this difference. The elemental formulas agree exactly. Six reviewed human actins contain this sequence.

| Study | Scans within 5 ppm of this form | Assigned actin | Assigned ELLAVPDNYK | Other assignments | Unassigned |
|---|---:|---:|---:|---:|---:|
| [PXD027456](https://www.ebi.ac.uk/pride/archive/projects/PXD027456) | 299 | 183 | 54 | 0 | 62 |
| [PXD041543](https://www.ebi.ac.uk/pride/archive/projects/PXD041543) | 440 | 234 | 64 | 71 | 71 |

In [eight selected E102 spectra](../afractions/proxi_scores.csv) assigned to one of these two competitors, five gave only y1 for A. Three gave no A ion. We used the earlier 50-peak test. None gave a fragment that separates A from both competitors. The [scan counts](previous.csv) reuse earlier assignments. They count measurements, not people or molecules.

## Method and limits

[Plan](PLAN.md) · [Code](formula.py) · [Fragment predictions](fragments.csv) · [Counts](counts.csv) · [Offline check](check.py)

Sum [amino acid residue formulas](https://www.matrixscience.com/help/aa_help.html) and add one water molecule per complete peptide. Use [NIST isotope masses](https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ascii=ascii2&ele=&isotype=all) for carbon-12, hydrogen-1, nitrogen-14, oxygen-16 and sulfur-32. For [b and y ions](https://www.matrixscience.com/help/fragmentation_help.html), retain water only on the y side. Add the acetyl group only to the b side. Add one proton per charge using the [E102 value](../afractions/scan.py) of 1.0072764666 Da. Divide by the charge.

For each ion at charge 1 or 2 compare both charges of every other candidate. Check each predicted center within 20 ppm of the test ion. Separately flag any overlap of two ±20 ppm intervals. Both rules give the same number of distinct predictions here. The extra check allows one loss at a time, even where water or ammonia loss is unlikely. E102 scored only fragment charges below the precursor charge. For a precursor at charge 2 use only charge 1 to compare with that score.

This calculation tests only two alternatives. It ignores other proteins, internal fragments, isotope errors, mixed signals and how often each ion appears. Several consistent breaks would be more informative than a single peak. Even a good match to this short piece cannot show that cells made the entire 42-amino-acid chain.

Run in this directory with Python 3.11 or later. No downloads or extra packages are necessary. The first command rewrites the four CSV files. The second checks them against the formulas and earlier records. The last command checks the [diagram](draw.py). Omit its flag to rebuild the diagram.

```sh
python3 formula.py
python3 check.py
python3 draw.py --check
```

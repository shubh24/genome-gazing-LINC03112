# E109. Does one A peptide contain an internal sulfur bond?

**We found no evidence for this bond in the two neuron runs. The test cannot exclude the bond.**

A is the predicted 42 amino acid peptide from LINC03112. Two of its amino acids are cysteines. Their sulfur atoms could join at positions 33 and 38. This would make a small loop in one chain. Chemists call this link a disulfide bond. A bond between two separate chains would make a dimer. We did not test dimers.

## What we tested

We used the same [PXD008795](https://www.ebi.ac.uk/pride/archive/projects/PXD008795) data as [E103](../aintactdev/README.md). Two instrument runs measured material from the HUES9 human stem cell line. The researchers made hypothalamic neurons from these cells. This is a new calculation on one cell line.

We checked 34,397 spectra. Each spectrum records fragments from an ion that the instrument selected. We first checked the mass of that ion before it broke into fragments. Da means daltons, a unit of mass. We allowed an error of 10 parts per million.

| Predicted form of A | Mass in Da | Nearest error in parts per million | Matches |
|---|---:|---:|---:|
| Internal bond | 4788.622883 | 122.79 | 0 |
| Bond and one extra oxygen | 4804.617798 | 169.33 | 0 |
| Bond and an acetyl group at the start | 4830.633448 | 37.92 | 0 |
| Bond and both changes | 4846.628363 | 27.52 | 0 |

## Why two earlier signals could cause confusion

A carbon atom can have a heavier form called an isotope. The instrument can select a peak that contains heavier atoms. A with the bond and two heavy carbon atoms has almost the same mass as ordinary A without the bond. The difference is only 0.008940 Da.

We tested this possibility after the first search. The two close signals were the same two spectra that E103 found for A without the bond. Neither gave enough fragments to identify A. Each matched only two possible breaks in the chain. The rule required at least six. Random changes to the order of the amino acids often gave as many matches. We have no evidence that either ion contained the heavier atoms.

## What this test can tell us

The instrument could measure ions in this mass range. It selected 2,703 ions with masses from 4,650 to 5,030 Da. The software also recovered 97 of 100 spectra that the authors assigned to chains with one cysteine.

The [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC6197775/) gives no clear step to break sulfur bonds during extraction. We cannot tell if the preparation preserved them. No reported HUES9 chain in the assignment file contained two cysteines. We had no verified example of an internal bond in these runs. The instrument could also have missed A during sample selection.

A stronger test would compare the same extract before and after a treatment that breaks sulfur bonds. A known peptide with an internal bond could show whether the method works.

See the [plan](PLAN.md), [methods](METHODS.md), [search settings](settings.csv), [run counts](coverage.csv), [all masses](masses.csv) and [two close signals](candidates.csv).

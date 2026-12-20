# Does the change from 3% to 79% repeat?

**The exact change remains unconfirmed.** Other human samples support an increase in RNA over the recipe as neurons develop. A large change in the proportion of complete RNA versions is a separate claim.

## What the original percentage means

The [original atlas](https://zenodo.org/records/16897791) retained two LINC03112 RNA models. The share assigned to the model with the recipe rose from 9 of 277 counts in stem cells to 403 of 508 in cortical neurons. The cells came from one donor. The percentages describe assignments to two models. They cannot tell us whether each read covers all 129 letters.

## Independent human tests

- In [GSE67528](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE67528), neurons had more RNA signal over the recipe in all 12 matched donors. All 12 also had more signal over the shared region. The median increase was 3.34 times for the recipe and 2.52 times for the shared section. The median change in the ratio was 1.11 times. This ratio is a separate calculation for each donor. It is not a percentage of complete transcripts.
- A short join associated with the recipe was already common in stem cells. Only 2 of 9 donors with at least five joins at both stages showed an increased share in neurons. In [GSE106589](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE106589), the share rose in 15 of 18 donor groups from precursors to neurons. This second study starts at a different stage.
- The [forebrain organoid study](https://pmc.ncbi.nlm.nih.gov/articles/PMC10842930/) contained two RNA models with the recipe. It had no matched stem cell baseline. An independent matched ENCODE comparison had only two informative stem cell reads and no informative neuron reads.

![Changes for 12 donors](neural/donors.svg)

## Mouse tests

We checked 373,306,028 short read pairs and 12,388,039 long reads in separate studies. In the [long-read study](https://www.nature.com/articles/s41597-022-01165-0), six reads span all 129 positions and both expected joins. The majority agrees with the predicted sequence at every position. The same reference helped select and align the reads. No individual read matched all 129 letters exactly. We found no reliable pair of RNA versions for a comparison with the human percentages.

## Other cells

In [GSE90749](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE90749), coverage of the recipe decreased in all 34 donor groups during differentiation into liver-like cells and fat cells. The shared region also decreased. This result weakens the idea that every type of developing cell shows the increase. The data do not establish that the increase occurs only in neurons.

## Detailed results

- [Original counts](longreads/report.md)
- [Human long reads](replication/report.md)
- [Short reads and donor comparisons](neural/report.md)
- [Sample quality checks](othercells/donor_check.md)
- [Mouse development](mouse/report.md)
- [Mouse long reads](othercells/mouse_long.md)
- [Mouse sequence agreement](othercells/mouse_consensus.md)
- [Other tissues](othercells/report.md)

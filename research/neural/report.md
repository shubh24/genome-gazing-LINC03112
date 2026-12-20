# Human RNA checks in other donors

The short reads show which RNA sections join together. They cannot establish that the start of the RNA includes all 129 letters. We used the junction from X 2,583,844 to 2,567,292 in GRCh38 as a marker. Shorter versions of the same first exon can use the same join.

We combined counts for each donor and stage. We divided the marker count by all observed joins into that site. We required at least five joins at each stage. The percentages are medians across groups.

| Study | Start | End | Groups with an increase | Ties | Median at start | Median at end |
|---|---|---|---:|---:|---:|---:|
| [GSE67528](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE67528) | Stem cells | Neurons | 2 of 9 | 1 | 83.3% | 81.8% |
| GSE67528 | Precursors | Neurons | 8 of 12 | 1 | 67.4% | 80.2% |
| [GSE106589](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE106589) | Precursors | Neurons | 15 of 18 | 0 | 55.5% | 78.9% |

GSE67528 includes cell clones with all three stages. The first two rows overlap. With at least one join per stage, the stem cell to neuron comparison gives 4 increases in 12 donors. Six of nine groups in the main stem cell test had a decrease. Thus the marker does not reproduce the large stem cell to neuron change. The high starting values could reflect shorter first exons.

In GSE106589 we applied the published sample exclusions and grouped by corrected genotype. The supplement gives 18 groups although the paper lists 19 people. We obtained 75 of the 76 accepted samples. With at least ten joins per stage, 13 of 15 groups showed an increase.

We also counted only the two joins that correspond to the two published long-read models. In GSE106589, 15 of 18 groups still had an increase. In GSE67528, only 1 of 9 groups had an increase from stem cells to neurons.

The data come from [Snaptron](https://snaptron.cs.jhu.edu/srav3h/snaptron?regions=chrX:2567293-2567294). See ../othercells/donor_check.md for sample labels. Use donorcheck.py and two.py in that folder for the final comparisons. The columns of all_joins.txt and two_joins.txt are group, start stage, minimum join count, paired groups, increases, ties, start median and end median. Earlier files stages.csv, prefix_groups.csv and sensitivity.csv precede quality checks.

## Coverage of the recipe itself

We obtained [Recount3](https://rna.recount.bio/) base coverage for seven projects. We analyzed 443 short-read runs after sample selection. We used GRCh38 X and Y positions 2,584,026–2,584,154 for the recipe and 2,566,029–2,567,292 for the shared region. Both sex chromosomes were included because they share matching sequences. For each donor and stage, we summed the base counts for each region. We divided by region length and by total coverage in billions of aligned bases. These counts do not distinguish RNA strands. They include possible signal from unprocessed RNA or overlapping transcripts. A result of zero means that coverage was below detection.

| Start and end | Donor groups | More recipe signal | More shared signal | Higher recipe to shared ratio |
|---|---:|---:|---:|---:|
| GSE67528 stem cells to neurons | 12 | 12 | 12 | 9 |
| GSE67528 precursors to neurons | 12 | 8 | 10 | 9 |
| GSE106589 precursors to neurons | 18 | 14 | 14 | 13 |

The first two rows refer to the same donors. We compared matched clones in GSE67528. Each group has data at all three stages. The other study starts with precursors. These samples overlap the join analysis. They are a second measure of the same RNA libraries.

In GSE67528 the median increase from stem cells to neurons was 3.34 times over the recipe and 2.52 times over the shared section. For each donor, we divided the change over the recipe by the change over the shared section. The median of these individual ratios was 1.11. It was 1.16 with a shorter 600-letter shared section. The small relative change does not reproduce the large change seen in the original atlas. There is no direct conversion between the coverage ratio and the fraction of full transcripts.

![Matched human donor changes](donors.svg)

## Other cell types

The [metabolic study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE90749) used 68 lines from 34 donors. We combined lines with the same numeric donor identifier. The recipe and the shared signal decreased in all 34 donor groups for both liver-like cells and fat cells. At the individual line level, the recipe signal decreased in 58 of 68 liver comparisons and 59 of 68 fat comparisons. This does not establish that the increase is unique to neural cells.

## Reproduction

Run parallel.py with study identifiers SRP056822, SRP124299, SRP126560, SRP041179, SRP047194, SRP094424 and SRP041159 as separate arguments. This uses pyBigWig with remote access and screen.tsv from screen.py. Run coverage.py, changes.py, metabolic.py and draw.py in order. The download step creates a local cache. See the [setup instructions](../../docs/REPRODUCE.md). None of these comparisons establishes which reading frame is translated.

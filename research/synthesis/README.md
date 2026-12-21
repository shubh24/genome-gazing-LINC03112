# Does the start of LINC03112 RNA change during neural development?

20 December 2026. This report combines a new test of public RNA starts with new calculations on earlier samples. All comparisons are exploratory.

**Our best lead is the choice of the first section of the RNA.** Two measurements support this idea. A study of long RNA molecules found a large change in one donor. A different study found a change at the corresponding start sites in one cell line. The experiments measured different things. Neither shows which peptide the cell makes.

## What we think the cell could do

A cell can start copying the gene at different positions. It can then join a different first section to the same last section. The DNA in the cell can stay the same.

| First section in the [human atlas](../longreads/report.md) | What the RNA contains | What we can infer |
|---|---|---|
| PB.107472.770 | Neither A nor B | This version cannot supply either recipe. |
| PB.107472.768 | Both A and B | The RNA can supply A. A ribosome can also encounter other start signals before A. |

A is the conserved recipe. Its 129 letters specify 42 amino acids and a stop signal. B starts 106 letters earlier. B groups overlapping letters into different sets of three. A ribosome is the part of a cell that reads these sets to make a peptide.

[The atlas](https://pmc.ncbi.nlm.nih.gov/articles/PMC13534637/) assigned 3.25%, 10.81% and 79.33% of the counts for these two models to the version with A. These results are for days 0, 4 and 30. All three cell stocks came from **one donor**. These values do not measure the percentage of neurons or the amount of peptide.

## New information from the start of the RNA

**Prediction.** If the choice of the first section changes, the relative signals at the two RNA starts can change. A uniform increase in all versions would leave their ratio unchanged.

[FANTOM5](https://genome.ucsc.edu/cgi-bin/hgTrackUi?db=hg38&g=fantom5) used a method called CAGE. It counts short sequences from the capped ends of RNA molecules. Each count is a tag. A peak is a group of nearby starts. Peaks indicate possible sites where copying starts. The amount of RNA also depends on how long it lasts.

The [published peaks](peaks.csv) on the correct strand give two useful matches. The marked base at 2,584,611 matches the first base of the atlas model with A. The other peak covers the first base of the atlas model without A at 2,609,183. Its marked base at 2,609,167 matches the start of the model without A in [GSE244655](model.csv). These positions use GRCh38 coordinates. We combined data for the matching region on X and Y. We cannot identify which chromosome supplied an RNA.

### One cell line has enough tags to see a pattern

The [sample collection](https://epd.expasy.org/mga/hg38/fantom5/fantom5.html) includes four cell line series. Each has three repeats on each of four days. We checked all 48 samples. The table gives the median number of tags per million for each day in line L2. Each median uses three samples. The numbers in parentheses are the sums of the original tags.

| Start region | Day 0 | Day 6 | Day 12 | Day 18 |
|---|---:|---:|---:|---:|
| Long model with A and B | 0.87 (5) | 4.50 (52) | 7.28 (78) | 4.06 (54) |
| Other model without A or B | 0.00 (5) | 7.06 (71) | 2.73 (34) | 2.90 (35) |
| Additional start near A and B | 0.00 (5) | 0.00 (5) | 1.25 (13) | 1.79 (22) |

Two repeats can have zero tags even if the third has five. A zero median does not establish absence. See [all samples](cage.csv) and [all four lines](days.csv).

**From day 6 to day 12, the two main signals moved in opposite directions in all three repeats.** For each repeat, we divided the long start signal by the other start signal. That ratio increased 2.27, 7.33 and 3.17 times. With 10, 25, 50 or 100 extra bases on each side of each peak, the ratio still increased in all three repeats. The exact order of the signals on day 6 depended on the width. The [width check](widths.csv) uses the same samples each time. We chose this time interval after we inspected the data. The days need not correspond to the same cell stages in other studies.

The three peaks together had 379 tags in L2. The other series had 3, 8 and 6 tags over all days. Their data cannot test the same prediction reliably. They have few tags in this region on either chromosome. The difference could reflect how reads map to X and Y. We draw no conclusions about differences between people or clinical groups.

**Limit.** A tag shows only the beginning. It does not connect the start to the 129 letters or to the final RNA section. We cannot use a fraction of tags as a fraction of complete RNA molecules. This result supports a change in start use in one series. It does not replicate the 3% to 79% estimate.

## How much of the change concerns the 129 letters?

We rechecked 186 sequencing runs from three studies in the [previous analysis](../neural/report.md). Coverage measures the amount of sequencing data over a region. We compared matched neural precursors with neurons. Precursors are cells that can develop into neurons.

| Median change from precursor to neuron | [GSE67528](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE67528) | [GSE106589](https://pmc.ncbi.nlm.nih.gov/articles/PMC5738408/) |
|---|---:|---:|
| Coverage over A | 2.20 times | 2.20 times |
| Groups with an increase over A | 8 of 12 donors | 14 of 18 groups |
| Coverage over a section shared by both models | 1.79 times | 1.72 times |
| Change over A relative to the shared section | 1.19 times | 1.31 times |
| Change over A relative to the next 169 letters in the same first section | 1.03 times | 1.04 times |

We calculated each ratio within a group before we took the median. The two values of 2.20 are rounded. The increase over A largely followed the surrounding first section. Part of the increase could reflect more RNA across the gene. The data give little support for a mechanism that selects only the 129 letters. They allow a change in the first section as a whole. They cannot measure the number of complete molecules.

The earlier comparison from stem cells to neurons in GSE67528 gave a different result. All 12 donors had more coverage over A. The median change was 3.34 times. Relative to the shared region, the median change was 1.11 times. In [GSE61476](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE61476), RNA over A increased between days 0 and 11 in all five matched groups. It decreased from day 11 to day 31 in all 12 groups. The shared region also decreased. The signal need not increase throughout development.

See [all paired comparisons](changes.csv) and [run counts](samples.csv). These measurements reuse samples from the earlier study of RNA joins. They are not independent replications of that study.

## Where does a ribosome start reading?

The cell first makes an RNA copy. Later, a ribosome can start reading that copy at a different position. These are two separate decisions. [Other genes](https://pubmed.ncbi.nlm.nih.gov/27430939/) show that the first decision can affect the second.

We checked three [RNA models containing A](starts.csv) for standard start signals. The numbers below are possible peptide lengths. They do not establish that a ribosome used a signal.

| Model | First base | Possible starts in the order a ribosome would encounter them |
|---|---:|---|
| Atlas PB.107472.768 | 2,584,611 | A short sequence of 26 amino acids, then B (73), then A (42) |
| [Organoid](../replication/report.md) PB.145791.1 | 2,584,379 | B, then A |
| Organoid PB.152461.1 | 2,584,187 | A |

The 26 amino acid sequence would end before B. Its possible start comes from a sequence scan. We have no evidence of its translation. The shorter organoid models have only seven and three reported counts. A missing beginning can make a long RNA appear short.

The extra FANTOM5 peak at 2,584,329 is before both B and A in the direction of copying. It is after the possible 26 amino acid start. Neither robust peak in this section starts between B and A. Across the full atlas we found [94 tags](atlas_totals.csv) in the interval that would retain A and exclude the B start. Only four were at the exact short organoid start. Thus the short model remains possible. There is little evidence here that a general loss of the B start explains the neural change.

## What could change our conclusion?

1. **Check how human ribosomes read this RNA.** The first choice is the original sequencing reads from [GSE180240](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE180240). The [study](https://pmc.ncbi.nlm.nih.gov/articles/PMC10198132/) includes data that help locate translation starts. The published [24 count tables](tables.csv) lack positions. The original conjecture already used this study. A new analysis would test a more specific question in the same data. Check known start sites first. Look separately for starts at A and B and for the corresponding three-letter spacing across the overlap. Report insufficient reads as inconclusive. The [previous frame check](../frames/report.md) illustrates this risk.
2. **Connect each start to the complete RNA.** In new donors, count long reads that preserve the capped start, all 129 letters and the join to the last section. Compare matched stages. Check for loss of the beginning of the RNA and ambiguity between X and Y. The [GSE244655](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE244655) summary cannot do this. Its only LINC03112 model lacks A. None of the 147,705 listed exons overlap A. This is a limit of the table.
3. **Separate a finished peptide from the act of making it.** A reliable detection of the full product in a membrane would establish its presence. A functional test would still need a measurable cell change after loss of A. Check the RNA, B and nearby DHRSX. If the same peptide from a different RNA restores the cell property, that would favor a function of the product. Failure to restore it can have other causes, including an incorrect amount or location.

## Other explanations

- **Amino acid sequence.** In [37 of 38 comparisons](../product/report.md) the last seven amino acids matched. In 32 comparisons their DNA differed. This favors a role for the amino acid sequence. An effect of the growing peptide during translation is still possible. A pause at position 35 alone leaves the later conservation unexplained. The [location of the proposed pause](../pause/report.md) also depends on calibration.
- **A stable membrane peptide.** The [sequence](../location/README.md) could anchor a peptide in a membrane. [Protein searches](../spectra/report.md) have no convincing match. The [small peptide control](../tunar/README.md) limits the strength of this negative result.
- **Specific partners and regulators.** The [sarcolipin control](../sarcolipin/README.md) failed to recover the known interaction from any of four angles under our rule. We cannot rank SERCA2 from those simulations. [Human](../ringpair/README.md) and [mouse](../gse222464/README.md) results do not identify one regulator of the first section. [Natural variants](../copyloss/README.md) have no clear link between loss of both copies and a measured outcome. Local DNA and RNA effects remain possible.

[Methods, controls and reproduction commands](METHODS.md)

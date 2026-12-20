# Does the RNF2 result depend on a few bases?

**The rise covers the full 129 letters. It also extends into both neighboring sections of the first exon.** This is a second calculation on the same [GSE104690 data](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE104690). It is not a separate experiment.

The [original paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC5797497/) describes a human embryonic stem cell line with inactive endogenous RING1 and RNF2. Doxycycline maintained a replacement source of RNF2. The researchers withdrew doxycycline and followed the cells for six days. The treatment changes many genes and the state of the cells. This study did not follow normal neuron development.

## RNA coverage

| Day | Positions covered out of 129 | Median raw depth | Signal over 129 letters | First exon | Shared last exon | Signal over 129 letters divided by shared signal |
|---|---:|---:|---:|---:|---:|---:|
| 0 | 108 | 1 | 0.41 | 0.48 | 4.02 | 0.10 |
| 1 | 129 | 4 | 1.39 | 0.88 | 4.10 | 0.34 |
| 2 | 129 | 6 | 1.75 | 1.18 | 4.02 | 0.43 |
| 3 | 129 | 6 | 2.94 | 2.37 | 4.26 | 0.69 |
| 4 | 129 | 10 | 3.86 | 2.29 | 5.70 | 0.68 |
| 5 | 129 | 11 | 4.35 | 2.83 | 7.26 | 0.60 |
| 6 | 129 | 7 | 2.42 | 1.29 | 4.60 | 0.53 |

The day 5 increase from day 0 was 10.63 times for the 129 letters, 5.87 times for the first exon and 1.8 times for the shared exon. The ratio was highest on day 3. All three 43-base sections had more signal on each later day than on day 0. The first measurement had very low depth. The change from that measurement is sensitive to a few fragments. Reads from separate molecules can cover all positions together.

## Controls and conflicting results

- The two RING1 and RNF2 short hairpin RNA libraries had signals of 0.23 and 0.60. The two Control2 libraries had 0.60 and 0.43. The other control pair had 0.26 and 0.61. The separate treatment did not show the large increase.
- The BCOR withdrawal series had low, variable coverage. Its 129-base signal fell to zero on day 5. BCOR depletion is a second biological treatment. It cannot control for all differences between cell lines.
- The two KDM2B knockout clones had higher signals than the single wild type sample. The shared exon rose more. The ratios were 0.51 and 0.47 versus 1.08 in wild type.
- Across all 25 libraries the track assigned all signal over the 129 letters to X. The same sequence on Y can map to X. These data cannot assign the signal to the chromosome of origin.

Each RNF2 time point has one library. We found no parallel series from the same cells maintained on doxycycline. The results support an association with the treatment. They do not establish direct control by RNF2, a change in transcription start use, or an effect in developing neurons.

## Reproduction

Run `python3 fetch.py` in [the adjacent folder](../brake/fetch.py) with a remote-enabled pyBigWig installation. Then run `python3 check.py` in this folder. The [per-library table](profiles.csv) lists SRR6144781–SRR6144805. See [ENA run labels](https://www.ebi.ac.uk/ena/browser/view/SRP119523). Index every aligned base in transcript order. Add X and Y coverage. Divide mean depth by the total aligned bases in billions. The X and Y sums are raw base totals. Use the [atlas model](../longreads/locus.gtf) for GRCh38 X 2,583,844–2,584,611 and 2,566,030–2,567,292 inclusive. The shared window is 1,263 bases. The broader 1,264-base window in earlier analyses starts one base earlier. This accounts for small differences in the shared signal.

# Can RING1 and RNF2 substitute for each other at LINC03112?

**We did not find a repeatable increase specific to the 129 bases after combined loss.** One human stem cell experiment still has a large increase. It starts when many other genes also begin to change. We found no independent test with both single losses, both genes disabled together and a control in the same human stem cell line.

RING1 is also called RING1A. RNF2 is also called RING1B. They can help place the same chemical mark on a protein that packages DNA. If either protein is sufficient to keep this RNA low, losing either one alone should have little effect. Losing both should increase the RNA. If this effect favors the version with the 129 bases, the signal there should rise more than in the section that both RNA versions share.

## H9 human neural precursors

We found a [human neural precursor study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE252447) that removed RING1 while leaving RNF2 intact. The [authors](https://pmc.ncbi.nlm.nih.gov/articles/PMC11387726/) measured a chemical mark called H2AK119ub1 on proteins that package DNA. The overall amount did not decrease significantly after RING1 loss. They suggested that RNF2 can compensate. The measurement covers the entire cell. It cannot establish what occurs at LINC03112.

We first checked the [public gene estimates](npc.csv). Two of 15 samples lacked NCBI values. None of the [six original gene count tables](h9_author.csv) for knockout and wild type cells listed LINC03112 by that name or its former name. We therefore searched all **210,470,490 read pairs** from those six samples. All archive checksums and read counts passed.

| Source | Suffix | Target pairs | Shared section pairs | Target rate per 100 million | PAX6 count in the authors' table |
|---|---|---:|---:|---:|---:|
| Control 1 | b | 5 | 77 | 13.5 | 3,373 |
| Control 2 | b | 6 | 104 | 18.1 | 4,005 |
| Control 3 | a | 4 | 10 | 10.9 | 299 |
| RING1 loss 1 | b | 7 | 75 | 20.9 | 3,028 |
| RING1 loss 2 | a | 0 | 7 | 0 | 271 |
| RING1 loss 3 | a | 0 | 5 | 0 | 315 |

The suffix refers to the last letter in the source file sample identifier. The authors describe two separate rounds of neural differentiation. All three samples with suffix b have over 3,000 PAX6 counts in the authors' tables. All three with suffix a have fewer than 320. PAX6 is a marker of neural development. The suffix may indicate a difference in cell state or in processing. We could not confirm that it identifies the exact experimental batch. The two suffixes occur in different proportions in the two groups.

Each target pair has a match of at least 30 consecutive bases. The average rate per 100 million pairs fell from 14.19 to 6.97 after RING1 loss. This is a decrease of 51%. The shared section fell by 53% and the independent count of PAX6 matches fell by 51%. The overall change does not appear specific to the target.

The result depends on which samples we compare. For suffix b, the one mutant library had seven matches. The two controls had five and six. Only four different read pair sequences account for the seven mutant matches. The two controls had four and six different sequences. For suffix a, the two mutant libraries had zero matches and the only control had four. Giving each suffix equal weight reduced the overall target decrease to 22%. The shared section decreased by 16% in that calculation. Each subgroup includes just one sample in one condition. We cannot separate the effect of RING1 loss from sample variation.

We also checked the joins that mark the two RNA versions. The first exon with the target gave ten join matches across controls and eight after loss. The alternate first exon gave 22 and eight. Both mutant libraries with suffix a lacked matches to either join. Only the mutant with suffix b contributed to the comparison. The test cannot establish a change in the fraction of complete molecules that contain the 129 bases. A second counting method confirmed both join counts and the exact target counts in all six saved sets of candidate pairs.

**Check on RING1.** The [GEO record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8001544) lists c.280delG. In the [reference transcript NM_002931.4](https://www.ncbi.nlm.nih.gov/nuccore/NM_002931.4), coding position 280 is A. We searched for all single-letter deletions at coding positions 250–310. The [RNA reads](h9_local.csv) support the loss of one C in a group of three Cs at 287–289, near the reported protein change at position 96. We found 203 exact matches to that change across the three mutant libraries and one across controls. We cannot resolve the difference in labels from RNA alone. The result supports an alteration in this region. We did not verify the exact reported DNA change.

**Check on protein binding.** The [protein study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE252485) reports 4,255 regions with reproducible RING1 or RNF2 binding. None overlaps the target. However, all eight [filtered tracks](h9_binding.csv) have zero signal over the entire LINC03112 interval. They are also blank in the last 10,000 bases we checked inside the region shared by X and Y. All eight show signal just outside that region. The study removed reads that could not be assigned confidently to a position. Our target has the same sequence on X and Y. These data cannot rule out binding.

See the [sample counts](h9_counts.csv), [rates](h9_rates.csv), [group comparisons](h9_summary.csv) and [deletion checks](h9_deletions.csv).

## Independent human data

The [HEK293FT study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE175676) tested loss of both proteins and partial suppression of RNF2 in the same human cell line. The cells are not neural precursors. The [original paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC8986528/) concerns the removal of RNA at genes that are normally inactive. Each group has two sequencing libraries. We used the authors' RNA coverage tracks. These give a measure of how much RNA overlaps each part of the gene.

| Condition | Signal over 129 bases in each sample | Mean signal over shared section | Mean whole gene RNA in TPM |
|---|---:|---:|---:|
| Control with a neutral short RNA | 1.125, 0 | 1.157 | 0.231 |
| Partial suppression of RNF2 by a short RNA | 0, 0 | 0.462 | 0.138 |
| Both genes disabled with neutral short RNA | 0, 0 | 0.679 | 0.140 |
| Untreated control | 0, 0.570 | 1.435 | 0.240 |
| Both genes disabled without short RNA | 0, 1.983 | 5.404 | 0.890 |
| RNF2 protein with two amino acid changes, no short RNA | 0, 0 | 4.639 | 0.704 |

TPM means transcripts per million. Compare the first three rows together and the last three rows together. The partial suppression reduced RNF2 RNA by 80%. A gene with a disabling mutation can still produce RNA. The amount of that RNA cannot tell us how much functional protein remains.

Without short RNA treatment, the mean signal over the 129 bases was 3.48 times the control mean after combined loss. One sample in each group accounts for all of this signal. The shared section rose 3.77 times and whole gene RNA rose 3.71 times. The nearby DHRSX gene rose only 1.03 times. With a neutral short RNA, both libraries with combined loss had zero signal over the 129 bases. We cannot attribute the difference between these comparisons to the short RNA. The cultures and other experimental conditions may differ. Very few reads cover this region. Only four of the 22 RNA tracks in the entire study had any signal over the 129 bases. Zero coverage can occur when sequencing misses a rare RNA.

The same group measured [RNA during production](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE175675). Each condition has one published file for the forward direction and one for the reverse direction. We compared files with the same direction. In the reverse files, the signal over the 129 bases was 1.84 in controls, 0.77 after partial suppression of both proteins and 0.64 after combined loss. Neither direction shows an increase with combined loss. The filenames prevent us from treating the two files as comparable repeats. We do not know how well these values estimate differences in RNA production.

## HAP1 cells

The [single loss study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE110142) used two reads of 101 bases per fragment. The target signals were 0.88 and 1.11 after RNF2 loss. The original two controls had 1.18 and 0.20. Two additional wild type libraries had 1.31 and 0.39. The signal after single loss falls within the range of the controls. Four libraries repeat our [earlier analysis](../brake/README.md).

The [combined loss study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE119538) used one read of 51 bases per fragment. The two libraries with combined loss had target signals of zero and 0.60. The remaining two libraries also lost BAP1. None is a wild type control. The study cannot establish a change from baseline. We did not calculate a ratio between the two studies. The HAP1 and HEK293FT signals use different units.

## Did the human stem cells change before the target increased?

We checked the [earlier H1 data](../rnfcheck/README.md). In this experiment RING1 was already inactive when the researchers stopped the replacement supply of RNF2. The first sample after the change was on day 1. The table gives day 1 divided by day 0.

| Measurement | RNF2 withdrawal | BCOR withdrawal in a separate line |
|---|---:|---:|
| Signal over the 129 bases | 3.39 | 1.09 |
| Shared section | 1.02 | 1.28 |
| Whole gene LINC03112 | 1.08 | 1.34 |
| SOX17 | 3.06 | 2.86 |
| GATA4 | 2.41 | 1.91 |
| SOX1 | 1.59 | 1.12 |
| PAX6 | 0.72 | 0.53 |

SOX17 and GATA4 can increase as cells take developmental paths outside the nervous system. SOX1 and PAX6 can mark early neural development. The markers changed in different directions. The [authors](https://pmc.ncbi.nlm.nih.gov/articles/PMC5797497/) observed changes across several developmental programs. The day 1 result cannot tell us which change came first. In a [separate test with the same engineered cell lines](https://pmc.ncbi.nlm.nih.gov/articles/PMC7408315/), withdrawal impaired formation of PAX6-positive cells under conditions that promote neural development.

BCOR is another protein in the same regulatory system. Several developmental markers also rose after BCOR withdrawal. The target did not show the same early increase. A rise in those markers alone is a poor predictor of the target response. BCOR withdrawal cannot replace a control group of the same RNF2 cells that continued to receive the drug. The [time series](time.csv) uses one library per day per treatment. This check is a new calculation on existing data.

## Supporting files

The [methods](METHODS.md) give exact commands, regions, units and exclusions. The [per-sample measurements](signals.csv), [HEK293FT group means](hek_summary.csv), [coverage sources](hek_sources.csv), [RNA production measurements](nascent.csv) and [gene estimates](genes.csv) give the individual results.

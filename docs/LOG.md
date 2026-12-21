# Research log

This record combines the main discussion, the neural and animal side discussions, and the agent reports. It preserves scientific decisions and failed tests. It omits private conversation. Dates refer to the research review. Earlier reports describe the information available at each step.

## 19 December 2026 — Initial question

- [Review of the conjecture](../LINC03112.md). We started with a known site in GRCh38, chrX 2,584,026–2,584,154 on the reverse strand. Coordinates here include both ends. The pseudoautosomal region also occurs on Y. The 129 bases cover a small part of the gene. The sequence comparison supports a constraint on A. It cannot establish a stable product or a calcium pump effect.
- [Early pause review](../pause.md). The rat cluster was already in the original report. We asked whether translation itself could have a role. We made no claim to discovery of a new pause. Further reading included the [community analysis](https://github.com/yuj1r0/claude-conjecture-01) and [Genomefolio](https://genomefolio.com/research/linc03112/). We do not count web commentary as independent data.

## 19–20 December 2026 — Raw data and controls

1. [Rat and primate screens](../research/history/early.md). We compared limited parts of files with a complete rat run. The complete run includes its initial part. We cannot count the two as independent observations. In the [later calibration](../research/pause/report.md) the peak moved from codon 35 to 30 or 31. Different choices of offset caused the change.
2. [Human studies](../human71/report.md). The published total across 71 studies gives 47, 52 and 25 footprints in three frames. The totals cannot recover the distribution by person or cell type. The six neural libraries are a separate test. The [control threshold](../research/frames/report.md) removed nearly all informative observations.
3. [Stage comparison](../stage-comparison.csv), [paired RNA](../rna-pairs/report.md) and [development](../development/report.md). We asked whether a signal in neural precursors reflected RNA amount or translation. The RNA signal rose from stem cells. The two replicates at each stage do not support a precise time for a peak. The [fraction analysis](../research/context/README.md) explains why the later stages remain uncertain.
4. [Animal comparison](../research/evolution/report.md). The aligned upstream start in dog, walrus and Arctic ground squirrel contradicted our early primate-only idea. A shared start does not establish a shared RNA start or a shared B stop.

## 20 December 2026 — Replication and detection

- [Human long reads](../research/longreads/report.md). We found the 3.25%, 10.81% and 79.33% pattern. The three stocks came from one donor. The atlas protein database lacked both complete predictions. A search restricted to that database would miss these entries.
- [Independent long reads](../research/replication/report.md). An organoid study supported the RNA structure. The stem cell and neuron comparison lacked enough reads. A separate processed Nanopore annotation omitted the target region. We did not interpret this as absent expression.
- [Human donor analysis](../research/replication_summary.md). We separated local RNA coverage from the share of reads across a join. The conclusions differed. We checked corrected donor labels, clone overlap, two denominators, minimum counts, other cell types and [adult tissues](../research/tissue/junction_report.md).
- [Mouse short reads](../research/mouse/report.md) and [long reads](../research/othercells/mouse_long.md). We found the expected connections. Sparse reads and reference selection limit the [sequence agreement test](../research/othercells/mouse_consensus.md). No comparable percentage is available.
- [Peptide lists](../research/peptide/report.md) and [raw spectrum analysis](../research/spectra/methods.md). We tested ten initial matches against known human fragments. All ten lost that comparison. We retained the [competing sequences and scores](../research/spectra/competition.csv).
- [Next questions](HYPOTHESES.md). The first priority is a matched long-read study with independent donors. A larger collection of short joins alone cannot settle the question.

## Record maintenance

For each later entry give the date, the question, the data and method, the result, the limit and the next decision. Link calculations and any superseded result. Update the main table in the same change.

## 20 December 2026 — RNA starts, lifetime and peptide function

- [Binding and accessibility](../research/switch/README.md). We tested direct NGN2 binding near both starts. There was no nearby peak at either time. Both regions already showed accessible DNA in another stem cell study.
- [Neural organoids](../research/need/README.md). Including day 11 changed the interpretation of the earlier endpoint comparison. Signal rose and then fell in all five complete groups. We checked all possible exclusions of three runs because the paper and index give different totals.
- [Amino acids after the possible pause](../research/product/report.md). The last seven residues are as well preserved as many earlier regions. This weakens a model in which only the growing chain up to position 35 matters.
- [RNA removal](../research/decay/README.md). Both stops pass a distance check. A comparison with 1,568 genes gives context only. Direct tests had too few marker reads. The need for the RNA and the function of A remain open.

## 20 December 2026 — Natural changes and four related tests

1. [RNA production](../research/production/README.md). The whole gene signal increased inside and outside the nucleus. We cannot assign the increase to new copies of the complete version.
2. [Nearby proteins](../research/regulators/README.md). Four neural candidates have nearby binding signals. None covered the exact start.
3. [Possible location](../research/location/README.md). The same region of A scores highest across 39 assemblies. The shuffle test does not prove membrane insertion.
4. [Natural variation](../research/natural/README.md). Two early stops, a start change, a stop loss and a B-specific stop give testable predictions. No linked outcomes emerged. [Larger losses and animal checks](../research/disruption/README.md) illustrate confounding by neighboring genes and reference differences.
5. [Cell types](../research/celltypes/README.md). Several cultures showed RNA signal. Eight runs per type in one comparison correspond to only one registered sample per type.

## 20 December 2026 — Search for loss of both copies

- [Small changes](../research/bothcopies/README.md). Two phased panels lacked records within the target. TOPMed reports 18 alternate copies for the stop at position 30. Frequency alone cannot establish the genotype of any person.
- [Large changes](../research/copyloss/README.md). The population structural variant file changed our assessment. Two overlapping intervals each have one reported homozygous deletion call. The counts cannot establish two distinct people. Read depth, the X and Y similarity and the unusually high XY fraction require further checks. We retrieved seven clinical records with zero-copy labels through the NCBI API. They involve larger intervals.
- [Health associations](../research/healthlinks/README.md). The searches did not establish a clinical outcome. The FinnGen nearby controls failed, so this source was inconclusive.
- [RNA variants](../research/rnaalleles/README.md). The saved fragments showed no alternate letters. Synthetic substitutions exposed bias in the earlier selection method. The new search passed synthetic checks. A full scan remains open.
- [Animals](../research/animalcheck/README.md). A check near DHRSX found the exact human peptide prediction in chicken. The old projection on chromosome 26 covered a different region.

## 20 December 2026 — Meaning of non_neuro

We checked the [recruitment rules](../research/copyloss/README.md#what-does-non_neuro-mean) and the two separate count fields in the structural variant file. Neither gives a clinical outcome. The deletion counts remain unchanged.

## 20 December 2026 — Regulation and the finished product

We screened existing studies for changes to proteins near the two RNA starts. The [RNF2 time course](../research/brake/README.md) stood out. A [base-by-base check](../research/rnfcheck/README.md) confirmed the local response. A separate treatment gave a different result. [Neural development data](../research/neuralreg/README.md) argue against one universal fall in RNF2 or KDM2B RNA. [Catalog searches](../research/finished/README.md) did not identify either complete product. Absence from a search list limits the interpretation of earlier negative results.

## 20 December 2026 — Raw mouse RNA after changes in RNF2 and KDM2B

The original gene tables lacked a Linc03112 entry. We searched [all 423,465,715 pairs from 18 libraries](../research/gse222464/README.md) for the mouse sequence. All archives passed the checksum and read count checks. We tested the intended changes in [Rnf2](../research/mouse_rnf2/README.md) and [Kdm2b](../research/mouse_kdm2b/README.md) in separate searches. All samples had full target matches and evidence of a connection to a later RNA section.

The primary rate in hippocampus changed by −7.3% for RNF2 and −8.9% for KDM2B. The KDM2B results were +3.1% in cortex and +13.8% in cultured precursors. The latter increase also occurred in a nearby RNA section. No comparison established a selective increase. Longer exact matches changed the direction of several small differences.

A short match could not distinguish two join positions. We added a longer join test and compared each of 100 fixed 30-base sections. The [methods](../research/gse222464/METHODS.md) explain the repeated sequence and the limits of these checks. The two search methods used the same samples. This experiment does not repeat the human test of combined RING1 and RNF2 loss.

## 20 December 2026 — Human regulators and protein detection

- [RING1 and RNF2](../research/ringpair/README.md). We asked if one protein can compensate for the other. A second human cell line gave inconsistent results after combined loss. A check of newly forming RNA did not show a large increase. In the original H1 experiment, multiple markers changed during the first day. The timing cannot establish direct regulation.
- [Human neural precursors](../research/ringpair/METHODS.md). We searched 210,470,490 raw read pairs from six H9 samples. After RING1 loss, the target signal fell about as much as the shared region. Only 22 pairs in all six samples matched the target. Sample composition affected the comparison. The RNA supports a local deletion in RING1. Its position differs from the public label on the reference we checked. We could not resolve that difference.
- [Earlier SERCA2 test](../research/sercacheck/README.md). We repeated the three HeLa file searches and included TUNAR. The original possible LINC03112 match in scan 8341 failed competition and a stricter fragment test. Two pump fragments passed. In [separate HeLa cultures](../research/sercacheck/context.md), neither the 129 bases nor TUNAR had measurable RNA signal. Two neural studies showed different developmental trends for the two genes.
- [Known peptide test](../research/tunar/README.md). A database flag in a neuron study led to predicted spectra. The published measurement tables had no TUNAR match. The program recovered seven ideal patterns. All seven weak TUNAR assignments in another study failed. We still lack an independently verified TUNAR spectrum for a positive control.
- [Human brain protein search](../research/brainserca/README.md). We checked all 60 peak lists from PXD000437. Some interrupted downloads included server error text. We retrieved the affected ranges again and checked all files against the archive checksums. The 945,117 measurements came from one person. We excluded seven measurements with missing or low charge. Of 1,604 spectra with a compatible mass, none passed the primary LINC03112 fragment screen. We recovered eight of 29 original SERCA2 assignments with the primary rules. The alternative rules recovered nine. The experiment used FE65 to collect proteins. It cannot test direct binding to SERCA2.
- [Possible TUNAR fragment in a control](../research/sercacheck/brain.md). Scan 3760 from OVII03997 matched a modified form of VITSENDEDR. In a separate search over 383 compatible measurements, 15 of 499 shuffled sequences reached at least the same maximum score. Nine did so with the fragment and intensity requirements. We also compared 175,184 alternative fragment forms for this scan. One had a higher score but insufficient intensity. These checks do not confirm the TUNAR assignment.

## 20 December 2026 — SERCA2 simulations

- Two online attempts gave no model. We repeated the [fixed structure comparison](../research/sercamodel/README.md) from the saved coordinate subset. Of 1,000 rearrangements, 590, 171 and 522 matched or exceeded the LINC03112 score for 7BT2, 6LLE and 7W7W respectively.
- Eight short runs used human SERCA2b membrane sections and 21-residue segments. The LINC03112 segment averaged 3.43 contacts against 4.49 at 0°. It averaged 4.88 against 0.61 at 180°. Both pTUNAR averages across angles rounded to 3.45. Initial constraint warnings stopped before the dynamics stages.
- We verified the 315 archived files. An [additional analysis](../research/sercamodel/stages.csv) of preparation found zero contacts in all starting boxes at 0.60 nanometres. At the end of preparation, LINC03112 and its control had one and two contacts at 0°, then nine and zero at 180°. A second calculation reproduced the counts for all 808 measurement frames at all four thresholds. These are checks of the original runs. No additional independent simulation entered the comparison.

## 20 December 2026 — Sarcolipin benchmark

- We recorded [the decision rule](../research/sarcolipin/PLAN.md) in commit 88befe2 before the dynamics runs. We used the rabbit pump and the matching rabbit sequence from 4H1W. We kept the two terminal amino acids fixed in the shuffle. The prior human pump work had a different sarcolipin sequence in its example code.
- [All eight simulations](../research/sarcolipin/README.md) finished. None of four angles met the two requirements. At 270° sarcolipin approached 15.90 of 18 pump positions on average but recovered only 2.14 of 28 specific pairs. We did not repeat LINC03112. A second experimental structure had 20 reference pairs in common with 4H1W.
- A [separate test](../research/sarcolipin/BOUND.md) started with the measured coordinates. It averaged 65.20% contact recovery over the final half. Changes in peptide preparation and the membrane limit comparison. This extra test did not change the original decision.
- All nine initial energy minimizations produced constraint warnings and then converged. The subsequent stages had no such warnings. We kept the original files and verified 386 archived files outside Git.

## 20 December 2026 — Review of RNA starts and translation

- [New public RNA start test](../research/synthesis/README.md). We checked 48 FANTOM5 samples on X and Y. One series supplied 379 tags across three peaks. The other three supplied 3, 8 and 6. The ratio of two start signals rose from day 6 to day 12 in all three repeats of the first series with sufficient data. The direction held for five window sizes. We chose the comparison after inspection.
- [Reanalysis of 186 runs](../research/synthesis/changes.csv). The median coverage over A rose about 2.2 times from precursors to neurons in each of two studies. Most of the change also occurred in the next section of the same first exon.
- [Sequence and table checks](../research/synthesis/METHODS.md). Different RNA beginnings can change the start signals available to a ribosome. GSE244655 lacks a model with A in the supplied annotation. The 24 GSE180240 tables lack positions. We now give higher priority to locating translation starts than to further tests of specific binding partners.

## 20 December 2026 — Research guide

We indexed the existing reports, including failed controls and calculations on shared data. [Stable question IDs](../hypotheses/README.md) link to [analysis IDs](../experiments/README.md) and [source groups](REFERENCES.md). The [technical overview](../RESEARCH.md) preserves the previous front page. This change adds navigation and verification. It adds no biological observations.

## 20 December 2026 — Table audit and sample overlap

We added [E057](../experiments/E057.md) for the earlier check of 24 GSE180240 count tables. We also [matched all 24](../research/synthesis/overlap.csv) to the SRP328685 records used in [E006](../experiments/E006.md). [E007](../experiments/E007.md) sampled parts of two zero-hour ribosome files from this study. Neither came from the six-hour treatment or its solvent control. The summaries lack fragment positions. The preference for A or B remains open. This is a metadata check. We added no independent biological samples.

## 20 December 2026 — Four parallel tests

- [Human neurons, E058 to E062](../research/initiation/README.md). We processed six ribosome libraries and the six matching RNA libraries. The original SRP328685 study also appears in E006, E007 and E057. These six-hour treatment and control files differ from the two zero-hour files sampled earlier. The main treatment comparison found 13 reads near B and two in solvent. The [separate check](../research/initiation/audit/README.md) uses the same data. We give B more attention as a possible start. Reading preference and completion are unresolved.
- [Regulation, E063 and E064](../research/startfactors/README.md). We tested 15 candidates against data already used in E025, E054 and E055. The association for MXI1 weakened after a check for cell division. A separate reduction test in K562 cells lacked adequate LINC03112 signal.
- [RNA lifetime, E065 and E066](../research/turnover/README.md). Two studies used a shared set of measurement regions that excluded the needed section. An indirect reanalysis of E055 found more processed RNA relative to intervening RNA. The increase also affected the shared final section.
- [Animals, E067 to E072](../research/animalstarts/README.md). The human B start at the same spacing was absent in five sequences from four species. Whole zebrafish showed more frequent RNA signal at later stages. A chicken brain record connected A with six later DHRSX sections. The checks of mouse beginnings and rat frames reused earlier files. Neither established which product occurs in cells.

We verified the counts and checksums for all 12 new human archives. We removed the 22,495,496,861 bytes of temporary SRA archives and kept the matching reads outside Git. The evidence register separates the main observations from controls and repeated analyses.

## 20 December 2026 · The letters around A and B

- [Alignment comparison](../experiments/E073.md), [direct primate checks](../experiments/E074.md) and [other mammals](../experiments/E075.md) extend E002 and E067. We checked missing intervals, alternate genomes and failed lookups. We counted one reference per species in the main table. The other checks reuse some of those references.
- [Model and reporter controls](../experiments/E076.md) ranked A higher in isolation. [Another table](../experiments/E077.md) contained no AUG entries. The human signal near B in E058 remains possible because B is first on a long RNA.
- [Complete pairs](../experiments/E078.md) extended the initial alignment. The first 113 monkeys included 91 matches at both starts. After adding the verified intervals we had 94 matches in 117 monkeys. All 17 apes matched. The human B stop occurred in all 17 and in no monkey. We also verified five cases outside apes. The [second amino acid](../experiments/E079.md) constrains the letter after ATG.
- [Bird and fish comparison](../experiments/E080.md) used the same three sites as E067. One zebrafish copy differed in 29 of 42 triplets. All specified the same amino acids. The [review](../experiments/E081.md) keeps the original cod and eel results separate from our checks. We did not repeat the full survey.

## 20 December 2026 · Search for the complete peptide A

- [E082](../experiments/E082.md) and [E083](../experiments/E083.md) extend the E040 sequence search. A longer database prediction does not establish an earlier start. The first expected fragment could distinguish the proposed starts. The last is shared.
- [E084](../experiments/E084.md) recovered fragments from six of 14 selected short membrane proteins in an adult brain study. [E085](../experiments/E085.md) examined brain fractions from another study. None of the 42,108 usable peptide rows matched A. [E086](../experiments/E086.md) found that three neural search lists lacked A. This last study shares the E058 publication but measured proteins.
- [E087](../experiments/E087.md) revisited the E059 and E060 neuron data. The last three A codons lacked a repeatable signal. [E088](../experiments/E088.md) extended E010 and found one possible precursor fragment. [E089](../experiments/E089.md) showed that one position in a control gene supplied 74 of 112 matching observations. The additional controls failed.
- [E090](../experiments/E090.md) checked two published tables from the same study as [E091](../experiments/E091.md). The direct search covered 2,059,870 spectra in 204 processed brain files. None of the 100 mass matches for A or the 164 matches across three modified forms passed the fragment test. [E092](../experiments/E092.md) missed most individual control assignments. [E093](../experiments/E093.md) and [E094](../experiments/E094.md) checked competing sequences and alternative rules on the same spectra.
- [E095](../experiments/E095.md) found earlier PhyloCSF regions covering A in the correct frame. [E096](../experiments/E096.md) reviewed a report of model predictions without reproducing the map. Neither test measured a peptide.

Prioritize a direct search in developing neurons with A included and short membrane proteins as controls. Keep the MXI1 and cod and eel follow-ups on hold.

## 20 December 2026 · Pond review and sequence checks

- [E097](../experiments/E097.md) compares the public article with the earlier tests. We did not repeat the evolutionary models. A rate ratio cannot establish peptide production. Public variant counts do not identify health outcomes.
- [E098](../experiments/E098.md) reuses E001, E004 and E034. The three proposed sites matched across 38 references. So did 34 other positions. Two rare human replacements at histidine 40 lie outside B. [Zinc binding](../hypotheses/H033.md) and [a disulfide bond](../hypotheses/H034.md) remain open.
- [E099](../experiments/E099.md) rechecks the same three fish sites as the article. We included the last two letters of each stop. The ray matches 42 of 42 amino acids. Each shark matches 41 of 42.
- [E100](../experiments/E100.md) found TGA after the 42 groups in each of the 38 earlier nonhuman references. The triplet alone cannot identify a different reading of that signal.

Next, search the original spectra from developing human neurons in PXD035950, then the brain fractions in PXD027456. Include A, competing sequences and short membrane controls in both searches. These searches are still proposals.

## 20 December 2026 · Direct searches, RNA reading and jawless fish

[Pond’s public article](https://spond.github.io/CV.js/blog/2026-12-18-linc03112-microprotein-conjecture-25.html) credits Tom (@Tom33536) with suggesting the shark comparison. The question about reading past UGA came from the 18 December discussion between Tom and @sergeilkp, as shown in the supplied screenshots. We have no verified public link to that part of the discussion. These suggestions motivated checks. The evidence comes from the source data listed with each test.

The proposed searches of PXD035950 and PXD027456 now have results. The following records distinguish new datasets from new calculations on earlier material.

- [E101](../experiments/E101.md) follows E086. The targeted search included A in the original 14 cultured neuron and cortex files. No A fragment passed among 324,394 spectra with peaks. The searches also missed pTUNAR. We cannot assume it was present.
- [E102](../experiments/E102.md) reuses the ten brains from PXD027456 in E085. There were 642 mass matches in 70 runs. The study assigned 335 to other sequences. The fragment test checked 95 of the 307 unassigned spectra and 11 with other assignments. None passed for A. Eleven of 12 control spectra passed. One GAPDH control failed. In one pellet spectrum an actin fragment explained nine cuts. A explained one. A 24-amino-acid piece of the known membrane protein UQCR11 also lacked a direct assignment.
- [E103](../experiments/E103.md) used two neural cultures in PXD008795. Of 90,564 spectra, seven had compatible masses. No candidate passed. The method recovered 60 of 61 assignments for other chains of length 42. Those chains lacked a comparable water-repelling segment. Adult peak downloads were incomplete. We reviewed adult assignments separately.
- [E104](../experiments/E104.md) reuses three RNA models and earlier neuron data. All three retain UGA. Readthrough could yield 133 amino acids. The frame counts depend on the method. The structure test recovered 12 of 24 eligible controls. We found no clear evidence of readthrough or selenocysteine insertion.
- [E105](../experiments/E105.md) identified two sea lamprey sites and one Atlantic hagfish site. All preserve human positions 19–37. Tyrosine replaces cysteine at 38. This weakens a universal requirement for the proposed three sites. A role in jawed vertebrates remains possible. The origin of the two lamprey sites remains open.
- [E106](../experiments/E106.md) tested 12 motor neuron lines. Of 598 scans with compatible masses, 478 had other assignments. The 120 unassigned spectra failed. All seven selected controls passed. The two fractions contain mixed material. These counts cannot locate A.
- [E107](../experiments/E107.md) uses a second method, Sage. The six NGN2 files are the same as in E101. The number of accepted neuron spectra containing cysteine was seven with the published setting, 11 without a change and 582 with a possible gel reaction. These 582 spectra represented 94 different sequences. All three searches missed A, B and the five membrane controls of length 42 or less. The exploratory gel setting does not identify a chemical reaction. A separate test used the verified liquid file from one E102 pair. The pellet file failed the archive check. The verified liquid file yielded neither A nor B among 25,835 accepted assignments. No comparison of the two raw files was possible. The separately retrieved E102 records remain usable.
- [E108](../experiments/E108.md) reuses the 12 donors of E014 and E045. RNA for three cell surface pumps rose with RNA over A in every donor. Many other genes also rose. ATP2B2 and ATP2B3 showed an early association with the shared RNA region as well. There is no evidence here of a specific contact.
- [E109](../experiments/E109.md) reuses only the two hypothalamic files from E103. No primary mass matched the proposed chain with a bond between cysteines 33 and 38. The two candidates after an isotope shift were the same two weak spectra. No control established recovery of this type of bond.

## 20 December 2026 · A modified start of A and an actin fragment

[E102](../experiments/E102.md) counted 642 brain spectra with masses that could fit several pieces or forms of A. The follow-up uses 299 of those spectra. It concerns just the first ten amino acids with an acetyl group and an extra oxygen. The study assigned 183 of these 299 to an actin sequence. An assignment is the original study's interpretation of a measurement. It is not an independent confirmation.

- [E110](../experiments/E110.md) compared the atoms in the two pieces. The formula is identical. The small difference in the earlier mass table came from rounding. A different sequence, ELLAVPDNYK, also fits the original mass window. The predicted fragments can distinguish the sequences. This calculation adds no new samples.
- [E111](../experiments/E111.md) checked 82 of the 299 spectra. Thirteen were in the earlier E102 fragment search. Actin scored higher than A in all 54 checked actin assignments. Only 50 met the main actin rule. None of the 82 passed for A. We had matching charge and mass information for 64.
- [E112](../experiments/E112.md) reused these 82 spectra. The main test found no separate fragment of A. In 276 pairs of known spectra, it recovered a second signal at 10 percent peak height in only six pairs in one direction and 13 in the other. Weak mixtures remain hard to detect.
- [E113](../experiments/E113.md) revisited E106. Of the 440 motor neuron scans near the same mass, the study assigned 234 to actin. We used the first 24 runs for selection. We obtained 66 of 133 selected spectra from ten cell lines. Twenty spectra overlap E106. The test recovered all 22 checked actin assignments. None of the 66 passed for A.
- [E114](../experiments/E114.md) used the scan times for all 299 brain measurements. The main test flagged a group near minute 189 in eight brains. The instrument was returning to its starting solvent. Actin also appeared at this time. A follow-up during the main separation found no separate group in three brains.
- [E115](../experiments/E115.md) reused the E085 human reference. Of 668 comparable starts after the two chemical changes, 507 had an exact formula match to a piece of another protein. This is a comparison to any piece. It cannot give the chance of observing the specific actin fragment.

We stopped further downloads and put the [actin search](../hypotheses/H040.md) on hold. Both fragment subsets depend on retrieval order. We kept the incomplete counts and control failures. Neither establishes that A is absent. The priorities remain evidence for a complete chain and a separate region of A.

## 20 December 2026 · Ribosomes in fish and patterns across mammals

- [E116](../experiments/E116.md) tested both zebrafish copies. In one day 5 sample, two signals at the last codon held 17 of 29 units on chromosome 1. We checked this pattern after seeing it. The planned rule failed for both copies. The day 5 control grouping fell below 50%. An earlier start can lead to the same stop. The 48-hour profile passed calibration but had only one position in A. The candidate table and the profile reuse the 48-hour study.
- [E117](../experiments/E117.md) reused the E073 alignments. We left out the species used to choose the interval. Across 323 species, 322 matched all 19 amino acids. The [second hare genome](../research/acoremap/HARE.md) repeated the exceptional sequence. Adding missing rodent references changed the count to 323 of 325. Other windows were at least as conserved. We found no clear preference for one side of the proposed helix.

## 20 December 2026 · Check of the day 5 peaks

[E121](../experiments/E121.md) reuses the day 5 sample in E116. The raw file contained 121,349,883 reads. The same placement rule reconstructed all 38 units at the seven sites on two chromosomes. The 17 reads at the last chromosome 1 codon shared one starting letter. The alternative positions came from different read lengths. No length passed calibration. The tests with real and internal ends are exploratory.

## 20 December 2026 · Rat hippocampus

- [E122](../experiments/E122.md) revisited the file used in E008 and in part in E072. At codons 2 through 34, 18 of 36 different reads fit A under the original rule. Checking the rule on the complete file left two lengths. Of the 20 different reads that remained, seven fit A. We withdraw any ranking of rat as the species with the strongest evidence. The RNA supports the rat prediction at all six differences from human A.
- [E119](../experiments/E119.md) checked protein fragments in other samples. Of 39 neuron spectra at a compatible mass, none passed for A. We recovered 11 of 15 controls. Of 317 combined slice measurements at a compatible mass, 158 lacked an accepted sequence. We could not verify their fragment spectra with the first index tests.
- [E120](../experiments/E120.md) found no match to eight forms in 566 mass measurements from 5,272 cells. All 5,537 cells in a second set had scores only for a target list that lacked A. The two sets come from the same study.
- [E118](../experiments/E118.md) used both original PXD005424 hippocampus files. No convincing A emerged in 10,970 surveys and 11,051 fragment scans. The initial test found seven of seven and 23 of 24 previously assigned forms. The close masses in the two workbooks fit a short thymosin sequence. We checked this alternative after seeing the assignments.
- [E123](../experiments/E123.md) traced the E119 index mismatch to the way the instrument numbers its measurements. We recovered one part of one unknown scan. It had zero of nine matching cuts. Two readings of a known peptide failed the control threshold. None of the 158 unknowns met the test for a repeat of a named sequence. This test also missed most known repeats.
- [E124](../experiments/E124.md) identified PXD016552 from the same publication as SRR9596299. This corrects the initial study search in E119. The table had 115 compatible masses for the first piece at five parts per million. Both checked spectra favored other sequences. The search mass limit excluded intact A.
- [E125](../experiments/E125.md) found one of 34 local reads at the expected first letter of 35 in the calibrated complete Biever run. The five nearby reads in the same codon shared one fragment. The original Glock observation remains unresolved.
- [E126](../experiments/E126.md) reused the same file. In 6,664 matched genes the signal ratio for aspartate–alanine against aspartate–valine was 0.79. The exact surrounding sequences had insufficient data.
- [E127](../experiments/E127.md) checked 147,013,455 reads from three separate mouse neuron libraries. After exploratory removal of five terminal letters, 319 reads matched. No length passed the position checks.
- [Rat research paused](RAT_PAUSE.md). We stopped all remaining retrieval and analysis. We saved the finished tests, failed controls and incomplete checks. In E124 we retrieved two of 30 selected candidates and one of five controls. We recorded the other 113 of 115 possible matches as unresolved. No background requests remain.

## 21 December 2026 UTC — Assessment after 127 analyses and one library check

- [Assessment](ASSESSMENT.md). We favour a role for the amino acid sequence. The available evidence cannot distinguish a role during the end of reading from one after release. We set a decision rule for a possible comparison of 19 mouse strains. We did not start it. The rat studies remain on hold.
- [E128](../research/alibrary/README.md). We compared the published library with the existing human predictions from E067 and E002. Of 11,338 entries, 136 had 42 amino acids. None contained A. This is a check of a new source. It adds no evidence about a biological effect.

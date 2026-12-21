# Technical overview of LINC03112

[Home](README.md) · [Research map](MAP.md) · [All analyses](experiments/README.md) · [Current priorities](ROADMAP.md)

Read [the assessment after 127 analyses](docs/ASSESSMENT.md) for the leading explanations and the conditions for another test. [E128](experiments/E128.md) records the limits of a published expression library.

This page includes the RNA start analysis and the subsequent tests. Follow the links to the underlying reports for counts, methods and qualifications.

**20 December 2026 · The RNA change has partial support. The function of the proposed peptide is unknown.**

[Genome Gazing conjecture 25](https://conjectures.claude.com/genome-gazing/25) asks whether a conserved sequence in LINC03112 encodes a functional small protein. This repository records independent calculations on public data. Some tests reuse the original studies. We did no laboratory experiments.

## From rat ribosomes to rat proteins

**[Rat work is on hold.](docs/RAT_PAUSE.md)** The new analyses do not identify the intact chain or establish a delay at codon 35.

The [partial rat analysis](experiments/E072.md) motivated a search for the chain in the same tissue. The protein studies have no confirmed sample match. We cannot use one to measure how often a ribosome in the other study released A.

[The full analysis](research/arattarget/README.md) reuses SRR9596299 from E008 and E072. It recovered 124 earlier matches among 31,248,323 reads. Hiding each tested codon during the search gave support for the six changes from human A. A codon is a group of three RNA letters. Short reads establish local sequence only.

For codons 2 through 34, [the original rule](research/arattarget/windows.csv) gave 11 of 22 different reads in A in the first part and 18 of 36 in the full file. With the full set of calibration genes, two lengths passed the same selection rule. In this subset the three groupings had 7, 2 and 11 different reads. Both rules keep the same position estimates for those two lengths. They change which reads qualify. The last group is insufficient evidence for the human B start. The earlier rat comparison found no equivalent start at that location.

The rn7 prediction at chromosome 20, bases 54,423,437 through 54,423,565, specifies 42 amino acids and a stop. Positions 3, 5, 12, 18, 36 and 42 differ from human A. The calculated neutral mass is 4,744.5967 daltons before chemical changes. [E118](research/aratintact/README.md) used four masses and the two hippocampal extraction methods of PXD005424. No published assignment matched A. The closest masses in each hippocampus workbook fit possible shorter forms of thymosin beta-4. We selected this comparison after observing the assignments.

The [two original files](research/aratintact/README.md) contained 10,970 surveys and 11,051 fragment scans. A survey measures ions before fragmentation. We found 23 fragment scans with a compatible selection interval and a matching pattern in the preceding survey. One close mass had no charge assignment. The nine matching cuts at the tighter tolerance fell to zero among the strongest peaks per mass interval. At most two cuts remained for A in any of these 23 scans. One known 47-residue membrane protein gave nine cuts in this test. The check also missed some known chains.

[E119](research/aratpieces/README.md) searched 11 forms of three short pieces and two longer combinations. In 141,225 usable scans from four neuron runs, 39 masses fit the first piece. None had sufficient fragment evidence for A. The strongest match had three of the six required cuts. In the 32 slice runs, 317 of 1,247,306 usable combined scans fit a predicted mass. Of 158 without an accepted sequence, 58 combined multiple precursor identifiers. In [E123](research/aratslices/README.md), we reconstructed the instrument numbering for one of the 32 runs. We recovered one measurement for one of the unknowns. No cut matched A. Both measurements of a known peptide failed the intensity threshold. A separate check by mass, charge and time detected 32.5% of known repeats. All 158 identities remain unresolved.

[E120](research/aratcell/README.md) compared eight forms with 566 measured masses in the first set of 5,272 cells. The closest mass differed by 30.76 parts per million. The tolerance was ten. The remaining 5,537 cells used scores for the original 165 targets. The two sets cannot supply independent identification of a missing sequence.

[E124](research/aratbiever/README.md) found the protein deposit from the same paper as the rat run. This corrects the initial search in E119. The settings capped peptide mass at 4,600 daltons. Intact A exceeds that limit. The assigned table had 58,504 different sequences with linked scans. None contained eight consecutive amino acids of A. Of 115 mass matches for the first piece, we obtained two spectra before the pause. Both supported other sequences more strongly. We cannot interpret the remaining 113 as either positive or negative.

### Could the amino acid at 36 explain a delay at 35?

The [position check](research/apause35/README.md) and [comparison in other genes](research/adapairs/README.md) reuse the E122 sample. With the full calibration, 34 exact reads had positions in codons 27–41. Only one estimate was at +102, the start of 35. Five were at +104. They shared one insert. The original report concerned a different experiment. We had 0.69% of the reads from the six untreated Glock runs.

In 6,664 matched genes, aspartate followed by alanine gave 0.79 times the signal for aspartate followed by valine. The interval from resampling genes was 0.70–0.89. The more specific three-amino-acid comparison had only 22 genes with a central read. Only two genes had both exact rat and mouse DNA spellings. Neither had a central read at these sites. The [three mouse neuron runs](research/amouse35/README.md) had RNA matches but no reliable position estimates. These comparisons cannot identify what causes a delay.

## Reading the zebrafish sequence

[E116](research/afishreading/README.md) used eight stages in GSE46512 and a separate measurement at 48 hours in GSE53693. At day 5, five positions on chromosome 1 had signal. Only two of the five positions had the expected grouping. Neither copy reached six. The two day 5 control sets gave 37.4% and 36.9% in the expected grouping. We required 50%. The 48-hour estimates passed calibration but had only one occupied position in A.

An extra comparison tested the two peaks at the end. They contained at least half the signal in 48 of 2,016 final windows versus one preceding window. With 1–10 occupied positions and 15–58 signal units, the counts were ten and zero in 240 pairs. With 22–36 units, neither group had a hit in 42 pairs. This exploratory comparison cannot establish whether reading started 180 letters before A or at A.

### Check of the original day 5 reads

[E121](research/afishraw/README.md) recovered all 38 signal units on the two copies from SRR836199. Eleven fragments of length 27 and six of length 30 began at +112 on chromosome 1. The 12th and 13th letters in those fragments give +123 and +124. Those estimates count from zero at the beginning of A. They have a common starting letter. No length met the original calibration threshold. We cannot determine the number of independent molecules. The sample is the same as in E116.

## Conservation and the proposed chemical roles

[E117](research/acoremap/README.md) excluded humans and the species used to choose the interval. In this set, 322 of 323 predictions match positions 19–37. Five of 23 equal-length windows had fewer differences when each genus had equal weight. In 3,531 of 25,000 random orders at least one window matched or exceeded this conservation. A model of positions 11–29 gave no clear preference for one side. [Adding mouse and rat](research/acoremap/RODENTS.md) gave 323 matches in 325 species. Rat and hare both differ at 36. [A second hare assembly](research/acoremap/HARE.md) agrees on the sequence, but contains multiple similar sites.

[Our review of Pond’s article](research/pondaudit/README.md) separates models of DNA change from measurements of the product. A reported rate ratio of about 57 favors preservation of the amino acids. It gives no probability of a functional peptide.

[The tail check](research/pondaudit/TAIL.md) reuses the same 38 nonhuman references as E001. Positions 33, 38 and 40 matched in all 38. So did 34 other positions. [A direct check of three fish references](research/pondfish/README.md) reproduced the reported amino acid sequences and DNA change counts. These observations leave zinc binding and a sulfur link between cysteines open.

[E105](research/adeep/README.md) found two regions in sea lamprey and one in Atlantic hagfish. They match 34, 34 and 35 of the 42 human positions. One lamprey sequence could start one triplet earlier. All preserve positions 19 through 37. Tyrosine replaces cysteine at 38 in all three. At position 40 the two lamprey predictions also differ from humans. This weakens a [universal requirement](hypotheses/H038.md) for the three sites. These assemblies cannot establish the age of A or the history of the lamprey copies.

## Evidence for the complete chain

A [human precursor fragment](research/aend/README.md) could place a ribosome near the last three instructions of A. Other known genes [failed to confirm that position estimate](experiments/E089.md). [PhyloCSF](research/framepost/README.md) detected a region with the same grouping of three letters as A. It cannot establish the exact ends or confirm a peptide. We did not reproduce the [Relome prediction](research/framepost/RELOME.md).

We first checked [8,302 protein forms in two published tables](research/aintact/README.md). We then searched [2,059,870 spectra](research/aprotein/README.md) from the same adult brain study. The latter test included 1,088,886 spectra without a protein assignment. The 204 processed files can include repeated measurements from one person.

We found 100 spectra with a mass compatible with unchanged A. Three possible chemical changes gave 75, 53 and 36 compatible spectra. None passed the fragment rule. [Known proteins](research/aprotein/COMPETITION.md) explained the strongest candidates better. A [less strict rule](research/aprotein/SENSITIVITY.md) also gave no match. The main rule recovered only 392 of 2,935 and 868 of 9,372 spectra assigned to two unmodified [control peptides](research/aprotein/CONTROL.md) within their mass ranges. These proportions cannot estimate sensitivity for A.

[E103](research/aintactdev/README.md) tested a different dataset, PXD008795. The study measured peptides without first using an enzyme to cut the proteins. Seven of 90,564 neural spectra matched a possible mass of A. None passed the fragment rule. In two cases stathmin 1 explained 16 and 19 cuts. A explained two in each case. The rule recovered 60 of 61 measurements assigned to other chains of length 42. Their properties limit their value as controls for a possible membrane peptide. The separate adult analysis used assignments only.

[E109](research/abond/README.md) reuses the 34,397 hypothalamic spectra of E103. The published search settings for this culture permit unmodified cysteine. No primary mass matched A with a bond linking its two cysteines. A shift of two isotope units gave the same two candidates already assessed as linear A. Both failed. The method recovered 97 of 100 assignments containing one cysteine. None provides a control for a chain with the proposed bond.

## Searches for pieces of A

The [three neural protein lists](research/aneural/README.md) lacked A. [E101](research/aneurons/README.md) tested the actual spectra in PXD035950. The 14 files gave 324,394 spectra with fragment peaks. No piece of A passed. [E107](research/areader/README.md) repeated the search on the same six cultured neuron files with Sage. Changing the assumed mass of cysteine affected the results. The published setting gave seven assignments with cysteine among 36,088 accepted spectra. No change at cysteine gave 11 of 35,560. A possible reaction with gel material gave 582 of 37,025. Those 582 spectra represented 94 different sequences. This exploratory comparison cannot identify the reaction. None of the settings identified A, B or the longer prediction. All three recovered four of 30 membrane controls up to 60 amino acids and none of five up to 42. These are separate methods on shared measurements. The gel setting gave seven possible masses for the last eight amino acids of A. Each spectrum supported just one cut. These are different measurements from the seven intact mass candidates in E103.

The 60-amino-acid prediction in [E083](experiments/E083.md) starts earlier than A. It shares the end of A. The 133-amino-acid prediction below starts at A and requires reading through its usual stop. The longer predictions thus make different claims.

[E102](research/afractions/README.md) returned to the ten postmortem brains from PXD027456 in E085. Of 3,693,166 usable masses in 70 runs, 642 matched a possible piece of A. The original study assigned 335 to other sequences. These included 183 assignments to a piece of actin. It shares the mass of a modified A start to six decimal places. The 307 unassigned masses included 302 matches to the start and five to the start and middle together. The fragment check covered all five longer candidates, 90 unassigned start matches and 11 other assignments. None passed for A. Eleven of 12 control spectra passed. One GAPDH control had five of the six required cuts and 14.81% of the signal. We required 15%. A control protein, UQCR11, gave more mass matches in the liquid than in the paired pellet. Its identified sequence occurred in seven of ten pellets and none of the paired liquids. A mass count alone cannot locate A.

One [pellet spectrum](research/afractions/proxi_scores.csv) matched the starting piece of A within one part per million. Its 50 strongest peaks supported one of nine cuts in A. They supported nine of ten cuts in an actin fragment, `EITALAPSTMK`. Using 100 peaks gave one and ten cuts respectively. This is index 5, a spectrum with an existing assignment. Five unassigned spectra favored the actin sequence under the first rule. The wider check did not confirm these five.

For a [second search with Sage](experiments/E107.md), the liquid file from one E102 pair passed the archive check. The pellet file failed the SHA-1 check and was excluded. The liquid search gave 25,835 accepted assignments from 54,794 spectra. Neither A nor B matched. The search found both soluble controls and no unique piece for any of the 149 membrane controls. It cannot establish a difference between fractions. The E102 comparison uses archived mass tables and separately retrieved spectra. All nine selected spectra in the verified liquid file gave the same decisions as the public records.

[E106](research/aneuralfractions/README.md) examined 12 human motor neuron lines in PXD041543. The 48 runs compared two fractions from each line. The mass screen retained 3,145,230 of 6,283,876 scans. Of 598 mass matches, 478 had other assignments. All 120 unassigned spectra failed the fragment test. The method retained seven of seven selected positive controls. In the broader panel, three of 14 short membrane proteins appeared in the lysate and five in the fraction enriched for nerve endings. No result places A in either fraction.

## Does an actin assignment leave room for A?

[E110](experiments/E110.md) explains why the mass match in E102 is exact. Add an acetyl group at the start of `MQSLISPVTK` and one oxygen on its methionine. This form of A and the unmodified actin fragment `EITALAPSTMK` have the same formula, C50H88N12O17S. Their predicted neutral mass is 1160.6111106 daltons. The small difference in [the original values](research/afractions/actin.csv) came from rounding. A third sequence, `ELLAVPDNYK`, is 0.0033713 daltons lighter. It also falls within the five parts per million search interval. The model predicts that fragments at eight of nine cuts could distinguish A from both alternatives. These predictions do not establish that either chemical change occurred in the samples.

The table counts the original study assignments. Each row is a subset of the earlier mass search. The studies used different numbers for the same chemical form.

| Study | All earlier mass matches | Matches for this form | Actin sequence | ELLAVPDNYK | Other assignments | Unassigned |
|---|---:|---:|---:|---:|---:|---:|
| [Adult brain, form 18](research/afractions/alternatives.csv) | 642 | 299 | 183 | 54 | 0 | 62 |
| [Motor neurons, form 5](research/aneuralfractions/choices.csv) | 598 | 440 | 234 | 64 | 71 | 71 |

E102 previously checked the fragments in 29 of these 299 brain spectra. E106 previously checked 73 of the 440 motor neuron spectra. These are overlapping observations. An assignment records the sequence that a study selected. Checking the smaller pieces can support that assignment. Ruling out a second peptide in the same measurement requires a separate test. Even a confirmed first piece would leave [the complete chain](hypotheses/H032.md) open.

[E111](experiments/E111.md) checked 82 of the 299 brain spectra. Thirteen of the 82 overlap the 29 previously checked. Actin scored higher than A in all 54 available actin assignments. No spectrum passed for A. The [mixture screen](experiments/E112.md) reused the 82 spectra. Of these, 64 had consistent charge and mass. We found no direct signal for A that the two competing peptides could not explain in the main test. The test often missed the weaker of two known peptides in computer mixtures. It cannot exclude a small amount of A.

[E113](experiments/E113.md) used the first 24 motor neuron runs for its selection. We checked 66 of 133 selected spectra from the two sample types. Twenty of these spectra overlap E106. The test accepted actin in all 22 checked actin assignments. A passed in none of the 66. Both the motor neuron and brain collections stopped early. We put the actin search on hold. Only new sequence evidence would justify another comparison.

[E114](experiments/E114.md) compared the times of the 299 scans across the same 70 runs. The planned test found a group of 18 unassigned scans in eight brains near minute 189. This was when the instrument returned to the initial solvent. Seven actin assignments occurred in the same time interval. A follow-up restricted to the main separation found 11 of the 17 unassigned scans within half a minute of an actin scan in the same run. None of the other groups recurred in three brains. Timing cannot identify A.

[E115](experiments/E115.md) used the same 20,414 reviewed human proteins as E085. Among 668 distinct comparable starting pieces, 507 had an exact formula match to another peptide after the two changes. Six different peptide sequences in 11 proteins had the formula of the modified A start. One of the six sequences occurs in six actins. None of the 668 comparison starts matched this particular actin formula. We chose the actin piece after seeing the assignments. These figures describe a reference list. They cannot predict which proteins a sample contains or which peptides an instrument detects.

## Could the chain extend past the stop?

[E100](experiments/E100.md) found TGA at the end of all 38 earlier nonhuman sequences. [E104](research/aextension/README.md) found that all three human RNA models retain this stop. Reading through it would allow 133 amino acids. The first 17 complete triplets after the stop precede the next AUG. The main human neuron test found one read in the A frame there. A wider range gave one of six. A check of fragment beginnings gave four of 15. These calculations reuse the same reads. A search for the structure that permits insertion of selenocysteine recovered only 12 of 24 eligible control genes. There was no qualifying match in the three RNA models.

## Calcium pump alternatives

[E108](research/apumps/README.md) reuses the 63 libraries from 12 donors in GSE67528. RNA over A and RNA for the cell surface pumps ATP2B2, ATP2B3 and ATP2B4 rose in all donors from stem cells to neurons. ATP2B1 rose in 11 donors. ATP2A2, which encodes SERCA2, rose in two and remained abundant. The changes for ATP2B2 through ATP2B4 had rank correlations of −0.077, 0.014 and −0.098 with changes over A. The earlier changes to the precursor stage for ATP2B2 and ATP2B3 also tracked the region the two RNA versions share. This cannot establish a specific interaction.

## Reading starts and the end of B

[New sequence comparisons](research/kozak/README.md) extend E002 and E067. The short regions around the A and B starts are shared across primates. A reporter model gives A the higher score in 195 pairs. On an RNA with both sites, B comes first. The model cannot measure the choice in a cell.

At the human spacing, the B stop separates the sampled apes and monkeys. Other mammals also have that stop. A change in the third base of A codon 38 can preserve cysteine and change the B stop to arginine. In [one zebrafish copy](experiments/E080.md), 29 different triplets preserve all 42 amino acids of A. These data cannot establish a role for a released peptide.

## What the RNA data now show

**The RNA beginnings changed in one human series. A separate human neuron study indicates that ribosomes can start near B.** A [new comparison of 48 FANTOM5 samples](research/synthesis/README.md) found enough data in one of four cell lines. From day 6 to day 12, the signal at the start linked to the 129 letters increased. The signal at the alternative start decreased. All three repeats showed the change. These measurements concern RNA ends. They cannot confirm a complete molecule or reproduce the earlier [3% to 79% estimate](research/longreads/report.md).

In [two human studies](research/synthesis/changes.csv), the median signal over the 129 letters rose about 2.2 times from neural precursors to neurons. Relative to the next 169 letters, the median changes were only 1.03 and 1.04 times. This supports a change in a larger section of RNA. The 186 runs in the analysis came from three earlier studies. They include a separate culture study in which the signal fell after day 11.

## Sarcolipin control

**We stopped before repeating the LINC03112 simulation.** In [eight simulations with rabbit SERCA1a](research/sarcolipin/README.md), none of four starting angles passed the [decision rule](research/sarcolipin/PLAN.md). The best sarcolipin run reproduced 7.63% of the measured contacts. We required 50% and a 10 percentage point advantage over a shuffle at three angles. A separate test started in the measured arrangement and averaged 65.20%. Keeping a supplied arrangement and recovering it from a different start are separate tests. The failure limits our method. It leaves the human SERCA2 hypothesis open.

## SERCA2 simulations

**The proposed peptide had more contacts than its shuffled control at one starting angle and fewer at the other.** The difference was already present at the end of preparation. The [eight simulations](research/sercamodel/README.md) tested short segments near a proposed site. They do not establish binding or a change in calcium transport. The earlier test with fixed structures also depended on the pump structure. See [methods and checks](research/sercamodel/METHODS.md).

## Latest human tests

**RING1 and RNF2.** The [human regulator tests](research/ringpair/README.md) did not show a consistent increase specific to the 129 bases. In six human neural precursor samples, we counted 15 matching pairs in controls and seven after RING1 loss. The rate fell by 51%. A section common to both RNA versions fell by 53%. The samples also differed in markers of neural development. In a separate human cell line, loss of both proteins gave different results under different test conditions. The [original stem cell result](research/rnfcheck/README.md) remains unexplained.

**Can we detect a known small protein?** The [TUNAR test](research/tunar/README.md) recovered all seven simulated patterns. Seven weak TUNAR matches from one public study failed our checks. The same test recovered 90 of 109 strong measurements of other peptides. We still need independent evidence that a sample contains TUNAR to measure the sensitivity of the test.

**The calcium pump.** The [human brain search](research/brainserca/README.md) covered 945,117 measurements in 60 files from one person. We found fragments of SERCA2. None of the 1,604 possible LINC03112 matches passed the fragment test. The researchers used FE65 to collect proteins. This experiment could miss proteins that bind SERCA2. In a [separate HeLa test](research/sercacheck/README.md), we recovered two pump sequences. The strongest LINC03112 candidate failed two checks. We cannot tell whether the proposed peptide changes calcium transport.

**One possible TUNAR fragment.** [One brain measurement](research/sercacheck/brain.md) passed the first checks. It came from the APP control. At a tighter mass tolerance it failed. All nine pump matches in the same comparison still passed. The [size check](research/brainserca/size.csv) also shows a limit of the brain study. Of the 1,005 entries in the original reports that we could link to reference sequences, none was as short as the proposed 42-amino-acid product.

**RNA during development.** In [12 donors](research/sercacheck/context.md), total LINC03112 RNA increased from stem cells to neurons in all 12. TUNAR RNA decreased in all 12. Neither comparison measures a peptide. See the [RNA chart](research/sercacheck/context.svg).

## What might control the RNA change?

**Mouse result.** We checked [all 18 RNA samples in GSE222464](research/gse222464/README.md). Every sample contained the complete 129-base sequence. The average signal in newborn hippocampus was 7% lower after loss of RNF2 in selected cells. It was 9% lower after removal of the part of KDM2B that binds DNA. The same KDM2B change gave a 3% higher average in cortex and a 14% higher average in cultured precursors. Each group had only two or three samples. Neither change gave a large, consistent increase. These measurements cannot give the percentage of complete RNA molecules with the sequence.

[Sample plot](research/gse222464/rates.svg) · [RNF2 check](research/mouse_rnf2/README.md) · [KDM2B check](research/mouse_kdm2b/README.md) · [Methods](research/gse222464/METHODS.md)

In [one stem cell time course](research/brake/README.md), the signal over the 129 letters increased after researchers stopped the supply of RNF2 in cells that also lacked functional RING1. By day 5 the local signal rose 10.63 times from a very low baseline. The shared exon increased 1.8 times. A [separate suppression test](research/rnfcheck/README.md) did not repeat the increase.

In [12 matched donors](research/neuralreg/README.md), KDM2B RNA fell and LINC03112 RNA rose in all 12. The original one-donor atlas showed a different pattern. Neither protein is an established switch. A [new catalog search](research/finished/README.md) found no complete match for either peptide. The catalogs did not test every possible product.

## Did anyone lose both copies?

**Two candidate deletion records. No confirmed two-copy loss with a known outcome.** The [structural variant check](research/copyloss/README.md) found one sample with a predicted two-copy loss at each of two overlapping deletions. They may be the same sample. Both calls need independent validation. The [non_neuro label](research/copyloss/README.md#what-does-non_neuro-mean) describes study recruitment. It cannot tell us how a person developed.

- [Small changes on both copies](research/bothcopies/README.md). No confirmed pair of early stops emerged. Public frequency totals do not show which changes occur together.
- [Health evidence](research/healthlinks/README.md). We found no published outcomes linked to the five single-letter candidates. Seven separate clinical records with large deletions do not isolate this gene.
- [RNA check](research/rnaalleles/README.md). None of 240 saved candidate fragments showed the five alternate letters. The earlier selection procedure favored the reference.
- [Animal check](research/animalcheck/README.md). Chicken has an exact match near DHRSX. Pigeon and flycatcher remain unresolved.

## Natural changes in humans and animals

**Two rare human changes predict an early stop. We found no linked health outcomes.** The usual prediction is 42 amino acids. One variant predicts 29 amino acids and the other predicts 25. Both would stop before position 35. Both also change the overlapping B sequence. No reported person had two copies of either change. Read the [variant table and limits](research/natural/README.md).

The smallest [human loss in the ClinVar interval search](research/disruption/README.md) includes many genes. A possible early stop in zebra finch disappeared in a newer reference. No confirmed animal loss explains the function.

| Additional question | Result |
|---|---|
| [Does RNA increase inside the nucleus?](research/production/README.md) | Whole-gene RNA rose 6.52 times from stem cells to precursors. We cannot separate production and lifetime for the 129 letters. |
| [Which proteins bind nearby?](research/regulators/README.md) | SMC3, MXI1, RAD21 and EZH2 have nearby signals in neural samples. Direct control remains uncertain. |
| [Where might the peptide go?](research/location/README.md) | A has a possible membrane anchor at positions 11–29. Its actual location is unknown. |
| [Which cells have the RNA?](research/celltypes/README.md) | Several neuron cultures show signal. The comparison with astrocytes has one registered sample per type. |

## What changed from 3% to 79%?

One human study assigned RNA reads to two versions of LINC03112. One version contains the full 129-letter sequence. The other lacks it.

| Development stage | Assigned to the version with the sequence | Assigned to both versions in total | Share |
|---|---:|---:|---:|
| Stem cells, day 0 | 9 | 277 | 3.25% |
| Intermediate cells, day 4 | 28 | 259 | 10.81% |
| Cortical neurons, day 30 | 403 | 508 | 79.33% |

The three cell stocks came from **one donor**. All three showed a large increase by day 30. The percentages measure assignments to RNA models. They do not measure the percentage of cells that make a peptide. The total for both versions per million counts increased by about 23%. See the [original calculation](research/longreads/report.md) and [individual samples](research/longreads/samples.csv).

**We have no independent replication of these percentages in humans or mice.** In 12 other human donors, neurons had more RNA over the 129 letters. A region common to both RNA versions also increased in all 12. A short read can show a local increase without identifying the complete RNA version.

[Read the replication report](research/replication_summary.md) · [Check the calculations](docs/REPRODUCE.md) · [Review the hypotheses](docs/HYPOTHESES.md) · [Follow the research history](docs/LOG.md)

![RNA changes in 12 matched donors](research/neural/donors.svg)

## What controls the change?

- [RNA starts](research/switch/README.md). Four samples showed no NGN2 binding peak within 5,000 bases of either start. Both regions were already accessible in stem cells. The relative signal increased at the start with the 129 letters in three controls.
- [Timing in brain organoids](research/need/README.md). All five groups with three time points had the highest signal on day 11. All 12 matched groups had less signal on day 31 than on day 11. The shared region also decreased.
- [RNA lifetime](research/decay/README.md). Both proposed stops meet a distance rule for removal of RNA after translation. We lack direct evidence of removal.
- [The end of A](research/product/report.md). The last seven amino acids matched in 37 of 38 animal comparisons. These amino acids do not exist yet at position 35. A pause there alone leaves their conservation unexplained.

## Current tests

A is a proposed sequence of 42 amino acids. Its 129 DNA letters include the stop signal. B starts 106 letters earlier. It uses a different grouping of the same letters into sets of three. In humans, B could encode 73 amino acids. The longer RNA model contains both sequences. RNA counts alone cannot tell us which one a ribosome reads.

| Question | Result | Evidence and limit |
|---|---|---|
| Does evolution preserve A and B? | Stronger support for A | [Sequence comparison](research/evolution/report.md). Some animals retain A and lack the human B stop at the same position. |
| Do other human samples contain the longer RNA? | Yes | [Long reads](research/replication/report.md). Two organoid models contain the sequence. The matched ENCODE samples had too few informative reads. |
| Do short RNA joins show the same increase? | Mixed | [Donor tests](research/neural/report.md). Only 2 of 9 donors increased from stem cells to neurons. From precursors to neurons, 8 of 12 and 15 of 18 groups increased. A shorter RNA can use the same join. |
| Is the change specific to neural cells? | Open | [Other cells](research/othercells/report.md) and [tissues](research/tissue/junction_report.md). RNA coverage decreased in all 34 donor groups for both liver-like cells and fat cells. |
| Do mice have the RNA? | Supported | [373,306,028 short read pairs](research/mouse/report.md) and [12,388,039 long reads](research/othercells/mouse_long.md). Six long reads span both joins and all 129 positions. [No single read matches every letter](research/othercells/mouse_consensus.md). We lack counts for a second comparable version. |
| Do ribosomes change from B to A? | Unresolved | [Pooled human results](human71/report.md) lack individual counts. Only 5 of 135 distinct sequence observations passed the [frame test](research/frames/report.md). All five came from one sample. |
| Do ribosomes pause at codon 35? | Position uncertain | [Rat calibration](research/pause/report.md). The peak moved when we changed the estimated ribosome position. |
| Can we detect a finished peptide? | No convincing match | [Published peptides](research/peptide/report.md) and [12 mass spectrometry files](research/spectra/report.md). Known protein fragments scored higher for all ten initial candidates. The tests could miss a rare peptide. |
| Does age or RNA location matter? | Exploratory | [Side analyses](research/context/README.md). The age groups contain different donors. Some cell fractions have one sample. |
| Does A control calcium transport or DHRSX? | Untested | [Initial review](LINC03112.md). Sequence similarity and gene position cannot establish a function. |

## Questions from this review

We completed the [human neuron start test](research/initiation/README.md) with six ribosome and six RNA files. The B signal passed the main rule. The reading inside the overlap depended on the sample and fragment lengths. Seek independent evidence at both starts and through the coding region. Check for a stable product separately.

The [MXI1 study](research/startfactors/README.md) left a general change in cell division as an alternative. The [RNA lifetime tests](research/turnover/README.md) found more processed RNA relative to a removed region. The available tables could not measure its lifetime. The [animal tests](research/animalstarts/README.md) found developmental change in zebrafish. They also found a connection to DHRSX in one chicken RNA. These observations require direct checks in the same cell type.

In parallel, look for complete RNA molecules from matched stages in additional donors. Require the beginning, all 129 letters and the join to the final section. Retain the [natural loss tests](research/copyloss/README.md) for cases with verified genotypes and outcomes. Further partner simulations have lower priority until a known interaction passes the control.

## Use this record

Run `python3 scripts/check.py` from the repository root for an offline check. The [methods guide](docs/REPRODUCE.md) separates these checks from large downloads. The [research log](docs/LOG.md) explains changes to earlier interpretations. Use the latest report if an early note differs.

This repository contains code, selected reference data, results and source links. Raw study archives and participant metadata stay outside Git. Check each source's terms before reuse. Cite the original studies and the Git commit for this analysis. These exploratory results have no independent peer review.

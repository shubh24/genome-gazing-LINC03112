# Hypotheses and tests

[All hypotheses by ID](../hypotheses/README.md) · [Research map](../MAP.md) · [Current priorities](../ROADMAP.md)

This detailed record preserves the original twelve questions and their later updates. The index separates additional questions and links each to its evidence.

The first question concerns RNA structure. The second concerns how ribosomes read that RNA. The third concerns what the product does. Several mechanisms can occur together. The order below gives priority to tests that can distinguish them.

## 1. Neurons select an RNA version that contains A and B

The [atlas](../research/longreads/report.md) supports this proposal in one donor. An increase in total RNA can also increase coverage of A. In [12 other donors](../research/neural/report.md), the median increase was 3.34 times over A and 2.52 times over the shared region. The median of the individual ratios was 1.11. The ratio of the two medians gives a different statistic.

The [FANTOM5 test](../research/synthesis/README.md) supports a change in the relative signals at two RNA starts in one cell line. Three others lack useful coverage. In two earlier studies, the signal over A largely followed the next 169 bases. We now favor a change in the use of a larger first section over separate selection of the 129 bases. This can occur together with an increase in total RNA. Changes in RNA lifetime remain possible.

For a direct test, select matched human donors before inspecting the counts. Require evidence for the RNA start, the entire sequence and the downstream join. Record shorter versions that share the join. Compare the proportion within each donor at each stage. Report the numbers of ambiguous reads and reads assigned to other versions. Check sensitivity to missing starts, mapping to X and Y, and duplicate reads. A high starting proportion or no change across many donors with sufficient data would weaken the general claim. The exact percentages need not be identical.

## 2. The increase is specific to neural development

The [liver and fat comparisons](../research/neural/metabolic.csv) argue against a universal increase with development. The [tissue comparison](../research/tissue/junction_report.md) tests adult samples. The [age comparison](../research/context/README.md) tests different people. Neither can replace a developmental test. Compare other lineages from the same donors with the same method. A similar increase in another lineage would disprove strict neural specificity. Test conservation of the change only where comparable RNA versions exist. The [mouse reads](../research/othercells/mouse_consensus.md) establish no such denominator.

## 3. The completed A peptide has a function

A conserved amino acid sequence and ribosome footprints support translation as a possibility. They cannot show that a finished product survives. The [protein list](../research/peptide/report.md) and [spectrum search](../research/spectra/report.md) gave no convincing detection. A rare or rapidly degraded product can escape both tests. Look for independent spectra that distinguish A from other proteins. Require a controlled error rate and assess whether the method can detect a similar short hydrophobic peptide.

The calcium pump proposal concerns SERCA, which transports calcium into cell storage compartments. No test here measured binding or calcium transport. A convincing functional test would need a specific change in transport attributable to A, with controls for the RNA and B. Conservation alone cannot identify a pump partner.

## 4. The act of translation has a function

A growing peptide may slow its own ribosome. The cell could then change RNA stability or other translation even if the completed peptide disappears. A cluster of fragments can also result from the way an enzyme cuts the RNA. The [offset tests](../research/pause/report.md) weaken the claim of a fixed pause at codon 35.

Use the original study's definition of the ribosome site. Calibrate each fragment length on known genes. Compare independent libraries and species at aligned amino acids. Check other nearby codons, fragment ends and repeated sequences. A reproducible peak would support a local delay. A regulatory effect would still need a separate test.

## 5. B produces a second peptide or affects translation of A

The upstream start could divert ribosomes from A. It could also produce a second stable product. The [human frame counts](../research/frames/report.md) cannot distinguish these explanations. The [alignment](../research/evolution/report.md) shows that the upstream start occurs outside primates. The human B stop can disappear while A retains cysteine. This observation weakens the case for one identical B product across mammals.

The [start comparison](../research/synthesis/starts.csv) gives a further prediction. A complete RNA that starts between B and A can supply A without the B start. Neither robust RNA start in this first section lies between B and A. The shortest organoid model could be incomplete. The longest model also contains a possible earlier start for a 26 amino acid sequence. No data here show that a ribosome uses it.

The [GSE180240 audit](../experiments/E057.md) leaves the human comparison open. Its 24 summary tables lack individual positions. The study also appears as SRP328685 in the earlier screen. An analysis of the original treatment and control reads would reuse the study.

Seek data that distinguish initiation at each start and show the three-letter spacing of ribosomes in the overlap. Compare A translation per RNA molecule with and without the B start. A separate B product requires evidence specific to B. The conservation test must account for constraints on A and shared ancestry.

## 6. The RNA itself or nearby DNA has a function

An RNA structure or a local DNA control element could affect the nearby DHRSX gene. Proximity alone gives no direction of effect. Compare expression of both genes in the same samples and account for tissue, sex chromosome mapping and RNA quality. A correlation can arise from shared regulation. A causal claim requires evidence that separates local DNA effects, RNA abundance and peptide production. None of our tests separates all three.

## 7. More RNA copies can result from more starts or slower removal

The [binding test](../research/switch/README.md) weakens the simplest local NGN2 model at 24 and 48 hours. It leaves indirect effects open. The [organoid result](../research/need/README.md) shows that an early increase can occur without reported forced NGN2. The signal can also fall later. Compare new RNA with existing RNA to separate production from [RNA lifetime](../research/decay/README.md). A difference in copy counts alone cannot establish need.

## 8. The last part of A matters

The [last seven amino acids](../research/product/report.md) stay similar even when their DNA changes. A growing peptide at codon 35 cannot use these later amino acids. Check for an effect at termination and for a released product. To separate the mechanisms, look for a change in neuron development when A is absent. Check if A from a separate RNA restores that function. Check the original RNA, B and DHRSX in the same comparison.

## 9. Natural changes can separate some of the mechanisms

[Two early stops](../research/natural/README.md) would remove position 35 and the end of A. They cannot separate a pause from a finished product. Both affect B. The stop at 30 would leave the predicted [membrane segment](../research/location/README.md) at 11–29 intact. The stop at 26 would interrupt it. Neither proves that a shorter product survives.

A more selective comparison uses rs2046169388, which predicts a stop in B while preserving the amino acid sequence of A. The rs2046169514 change alters the usual start of A while preserving the amino acid sequence of B. RNA structure and abundance could still change. The normal stop loss in A leaves position 35 present. Compare development, RNA and protein in confirmed carriers and comparable controls. We have no linked outcomes. Rare changes with no reported homozygotes cannot establish that loss is harmful or harmless.

## 10. A deletion could remove the longer RNA while leaving the shorter model intact

The [7,000-base call](../research/copyloss/README.md) spans the first exon of the longer RNA. The 126,141-base call spans both models. Confirm both chromosome copies and determine whether the calls describe the same event before comparing outcomes. The differences between the intervals cannot separate the models if both calls come from the same sample. Even a verified loss of the first exon would affect DNA regulation, RNA structure and both reading frames. A normal outcome in one carrier would not rule out subtle effects.

## 11. Reduced repression could permit the change

RNF2 and KDM2B are candidates for a process that normally limits RNA production. A [stem cell experiment](../research/brake/README.md) supports further study of RNF2. The change could be indirect. Test new RNA at each start before the cells change state. Compare matched cultures with and without the regulator change. Seek a reversal when the regulator returns. Check the full gene and nearby genes. A general increase would not explain selective use of the longer version.

### Mouse test of RNF2 and KDM2B

If either protein limits this RNA across the newborn hippocampus, its disruption could cause a large increase. [GSE222464](../research/gse222464/README.md) weakens this prediction. The average signal was slightly lower in both hippocampus comparisons. The result changed direction with a stricter match. In cultured precursors, a nearby RNA section rose about as much as the target after loss of the DNA binding region of KDM2B. The experiment cannot exclude an effect in a particular cell type. It also does not reproduce the human experiment with both RING1 and RNF2 inactive.

For a more specific test, compare complete RNA starts in the same type of precursor at the same stage. A selective effect predicts an increase in the fraction that contains the target. A general increase could raise counts for both RNA versions without changing this fraction. This test needs evidence for the different starts in that species.

### Human tests of the two regulators

If RING1 and RNF2 can each keep the longer RNA low, removing both should increase it more than removing one. The [human comparisons](../research/ringpair/README.md) do not show a consistent increase specific to the 129 bases. In H9 neural precursors, the average signal over the target fell after RING1 loss. The shared section fell by a similar amount. In another human cell line, loss of both genes gave different results under different conditions. The original stem cell result remains unexplained.

The decisive comparison would use the same cell line and the same stage for four groups. Both proteins would be active in one group. Two groups would lack one protein each. The last group would lack both. Measure whole RNA versions and cell state in each group. A return to the original RNA pattern when either protein returns would strengthen the case for compensation. We found no such complete comparison in human neural precursors.

## 12. The proposed peptide affects SERCA2

One prediction is that preparations containing the pump will also contain a fragment from the proposed peptide. The [HeLa search](../research/sercacheck/README.md) recovered known pump sequences. It could not identify the proposed peptide. The [human brain experiment](../research/brainserca/METHODS.md) collected proteins associated with FE65. It could show recovery in the same preparation. Even a confident peptide identification there could not establish direct contact with the pump or a change in calcium transport.

The [TUNAR test](../research/tunar/README.md) shows why a negative search has limited value. The scoring method recognized ideal patterns. We have no independently verified TUNAR measurement to establish how often it detects this small protein in real material. A useful positive control would start with a sample known to contain the small protein. The controls must cover sample preparation as well as the search.

We found [one possible TUNAR match](../research/sercacheck/brain.md) in a brain control preparation. This result has no independent confirmation. It cannot serve as the positive control. The original protein lists have a second limitation. Of 1,005 entries that we could match to reference sequences, none had 50 or fewer amino acids. The proposed LINC03112 product has 42. We could not match 349 other entries. See the [size check](../research/brainserca/size.csv).

The [two neural RNA studies](../research/sercacheck/context.md) show opposite changes for TUNAR and LINC03112 between stem cells and neurons. That observation concerns total RNA. It cannot tell us if the two products have related functions.

The [SERCA2 models](../research/sercamodel/README.md) tested a narrower prediction. If the sequence favours this particular site, it should retain more contacts than a rearrangement across different starts. The direction reversed with the angle. The model also failed to separate pTUNAR from its rearrangement on average. The pTUNAR binding site is unknown. We need a separate test with a measured contact location and independent starts before using this comparison to rank explanations.

The [sarcolipin benchmark](../research/sarcolipin/README.md) failed to recover the known rabbit SERCA1a contact pairs from nearby starts. A separate run preserved many contacts when supplied with the measured arrangement. A peptide can stay near the right pump region while making the wrong contacts. We therefore give little weight to the earlier LINC03112 contact advantage. We did not run another LINC03112 model. This test cannot reject a biological interaction.

## Changes after the four parallel tests

The [complete GSE180240 scan](../experiments/E058.md) updates the earlier summary table audit. It supports a possible human start near B. The main frame count in the overlap was too small. A wider comparison differed between samples. [Reading preference](../hypotheses/H014.md) remains open. Confirm the B start in independent cells and check for continued reading. The [animal sequences](../experiments/E067.md) weaken a model that requires the exact B position across species.

A [developmental change in whole zebrafish](../hypotheses/H026.md) is compatible with an effect outside neural cells. Test matched cell types. The [MXI1 screen](../hypotheses/H025.md) needs a neural comparison that accounts for cell division. The [intervening RNA test](../experiments/E066.md) does not distinguish processing from longer RNA lifetime. Measure newly copied RNA at both starts and the lifetime of complete versions.

## Start sequences and evolution, 20 December 2026

- [H028](../hypotheses/H028.md) weakened. Exact matches in monkeys contradict a start sequence unique to apes. In [H030](../hypotheses/H030.md) the two local checks favor A. They cannot settle [which reading human cells use](../hypotheses/H014.md).
- [H029](../hypotheses/H029.md) has support for a specific sequence pattern at the human spacing. The first B stop distinguishes these apes and monkeys. The stop also occurs in five other mammals. Keep the function of [B](../hypotheses/H005.md) open to several explanations.
- [H031](../hypotheses/H031.md) separates a universal explanation through DHRSX from a possible effect on that gene in some cells. The first is weaker. The second remains open. [Chicken and zebrafish](../experiments/E080.md) help check the conservation of A independently of a human B start.

## Does the complete chain exist in human cells?

[H032](../hypotheses/H032.md) asks whether we can identify intact A. [H003](../hypotheses/H003.md) asks whether the released chain has a function. Both remain open. The [direct brain search](../research/aprotein/README.md) found no convincing match. The rule also missed most spectra assigned to [known controls](../research/aprotein/CONTROL.md).

If developing neurons make A, a direct search that includes its sequence could find evidence at both ends. A [shared end fragment](../experiments/E083.md) alone cannot identify the whole chain. For [H004](../hypotheses/H004.md), an effect while the ribosome reads A remains possible even if a complete product also exists.

## Chemistry of the end of A, 20 December 2026

[Pond’s article](../research/pondaudit/README.md) suggested two questions. [H033](../hypotheses/H033.md) predicts binding of zinc at a specific site. [H034](../hypotheses/H034.md) predicts a bond linking two cysteines. Both remain open. Preserving those amino acids does not establish the physical structure or the chemical state of the chain. We would first seek evidence of [intact A](../hypotheses/H032.md).

## Reading through the first stop and the age of A, 20 December 2026

- [H035](../hypotheses/H035.md) asks whether ribosomes read UGA as an amino acid. This could give 133 amino acids. To establish it, look for one product across UGA. A separate start downstream can give some of the same fragments. The [RNA structure test](../experiments/E104.md) missed half the eligible controls.
- [H036](../hypotheses/H036.md) has sequence support in sea lamprey and Atlantic hagfish. [H037](../hypotheses/H037.md) asks whether two lamprey sites reflect a duplication. The [genome comparison](../experiments/E105.md) cannot determine their history.
- [H038](../hypotheses/H038.md) is weaker. All three jawless fish sequences predict tyrosine at 38. Cysteine at 38 could still matter in jawed vertebrates. Keep human zinc binding and a disulfide bond open.
- [H039](../hypotheses/H039.md) separates cell surface pumps from the internal SERCA2 pump. [The RNA changes](../experiments/E108.md) could reflect a general change in development. A direct transport test would first need evidence of A and the pump in the same membrane.

The [cultured neuron search](../experiments/E103.md) found no intact A. The [two screens](../experiments/E101.md) of [shared neurons](../experiments/E107.md) also found no accepted fragment of A. The next test of H032 needs evidence of sensitivity to a chain that is both short and strongly water-repelling. The current controls cannot establish this.

[E109](../experiments/E109.md) checked a specific prediction of H034. Linking the two cysteines changes the expected mass. No primary match appeared. The procedure recovered many chains with one cysteine. Such a chain cannot contain a bond between two of its own cysteines. A verified positive control for the bond is still necessary.

## A and actin in the same measurement, 20 December 2026

[H040](../hypotheses/H040.md) asks whether a spectrum assigned to an actin fragment could also contain part of A. [The mass calculation](../experiments/E110.md) gives an exact match for one modified form of the first ten amino acids of A. Two questions follow. Does A explain the smaller pieces better than the assigned sequence? Do signals specific to A remain when the other sequence explains most peaks? A match to the beginning alone cannot establish [the complete chain](../hypotheses/H032.md) or [its function](../hypotheses/H003.md).

[H041](../hypotheses/H041.md) asks whether a formula match to any other peptide is unusual. That prediction weakened. In [E115](../experiments/E115.md), 507 of 668 comparable modified starting pieces had such a match. A separate question would concern the frequency of observing the particular actin fragment in the same tissue. Counts from the reference proteins cannot answer that question.

The [brain comparison](../experiments/E111.md) and [motor neuron comparison](../experiments/E113.md) found no fragment pattern in favor of A. The [mixture test](../experiments/E112.md) missed weak controls. The [timing group](../experiments/E114.md) also included known actin assignments. We put the search on hold after partial retrieval. H040 remains open because we cannot exclude a weak second signal.

## Reading in fish and conservation across mammals, 20 December 2026

- [H042](../hypotheses/H042.md) remains open. Neither copy passed the [zebrafish test](../experiments/E116.md). The signal at the last codon could occur with either of two starts.
- [H043](../hypotheses/H043.md) addresses the proposed boundaries of positions 19–37. The evidence supports a broad area of conservation. The claim that this particular window stands out weakened after comparison with all equal-length windows.
- [H044](../hypotheses/H044.md) concerns one side of a predicted helix. The [mammal comparison](../experiments/E117.md) lacks enough changes to locate a binding surface. All 323 main predictions match three possible zinc sites. Many other amino acids also stayed the same.

## One fragment start in the day 5 fish sample

[H047](../hypotheses/H047.md) asks whether two estimated positions give independent evidence. [E121](../experiments/E121.md) traced them to a single starting letter in fragments of two lengths. We retain [E116](../experiments/E116.md) as the initial comparison. The follow-up weakens an interpretation based on counting two separate positions. It cannot identify the start of translation.

## Rat peptide and fragments, 20 December 2026

[H045](../hypotheses/H045.md) asks whether one 42-amino-acid rat chain can be identified. [H046](../hypotheses/H046.md) asks whether any expected piece occurs. A fragment could support translation without establishing release or the exact ends. The proposed rat chain differs from the human chain in all three expected digestion products. [The brain search](../experiments/E118.md), [fragment study](../experiments/E119.md) and [single-cell table](../experiments/E120.md) address different preparations. The ribosome data come from different material.

[H048](../hypotheses/H048.md) asks whether the grouping of letters for A is preferred. [H049](../hypotheses/H049.md) asks whether the RNA supports the six rat sequence differences. [E122](../experiments/E122.md) supports those six differences. Evidence for the grouping depends on the allowed lengths. We need another sample with reliable positions in several lengths to establish a preference.

## A possible effect of the next amino acid

[H050](../hypotheses/H050.md) asks whether V36A explains the proposed delay at 35. V36A means alanine in the rat prediction in place of human valine. If 35 refers to the next codon to read, this would put the growing chain at 34. [The position check](../experiments/E125.md) tests a necessary condition. It gives no stable assignment to 35 in the complete Biever file. We cannot resolve the published observation from Glock cultures.

[H051](../hypotheses/H051.md) predicts a general increase with alanine after aspartate. The [control genes](../experiments/E126.md) give a lower count. A specific effect in A could still depend on the surrounding amino acids. The [mouse data](../experiments/E127.md) are from a separate preparation and cannot isolate the change at 36.

## 21 December 2026 UTC — What would separate H003 and H004?

The [assessment](ASSESSMENT.md) keeps both explanations open. If A from a second RNA restores a lost function while the original RNA and B stay available, this would favour a role away from the original RNA. The second RNA must fail to restore the function when it cannot make A. A natural change at the end of A could narrow the question. It could affect the end of reading as well as the finished chain. [E128](../experiments/E128.md) found no A in the published library that we checked.

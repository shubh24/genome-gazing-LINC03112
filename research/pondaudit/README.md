# What the Pond review adds to the case for A

20 December 2026 · [Original article, 18 December](https://spond.github.io/CV.js/blog/2026-12-18-linc03112-microprotein-conjecture-25.html) · [Our separate sequence check](TAIL.md)

**The review strengthens the case that the amino acid sequence matters. The proposed chemistry remains open.** Sergei L. Kosakovsky Pond compared DNA sequences and human variants. He did not measure protein production. Some alignments overlap earlier tests here.

## How the claims compare with our results

| Question | Evidence and limits |
|---|---|
| What does 57 mean? | Across 230 mammals, Pond reports mean model rates of 1.305 for changes that preserve an amino acid and 0.023 for changes that replace it. Their ratio is about 57. This gives no probability of peptide production or function. A result of p = 0.506 for a difference in selection in primates leaves the difference unresolved. |
| Which part of A matters? | In [E003](../../experiments/E003.md), the final seven amino acids matched in 37 of 38 comparisons despite DNA differences in 32. [E004](../../experiments/E004.md) found the strongest water-repelling stretch at positions 11–29 using a fixed window of 19 amino acids. Pond considers 11–33. Neither calculation locates a membrane boundary. |
| Did rodents lose A? | Missing entries for nearby genes in a genome projection cannot establish a deletion. [E067](../../experiments/E067.md) located A on mouse chromosome 7 and rat chromosome 20. The predictions match 39 and 36 of 42 human amino acids. These locations alone cannot establish the history of a chromosome rearrangement. |
| Do monkeys have the same B peptide? | Human B starts 106 letters before A and reads different groups of three. In [E078](../../experiments/E078.md), 94 of 117 monkeys shared both human start regions. None had the human B stop at this spacing. All 17 apes did. The predicted human length of 73 amino acids cannot be assumed for monkeys. These sequences cannot tell us whether reading B reduces production of A. |
| What do human variants show? | Pond reports 59 copies with changes that preserve an amino acid and 15 with replacements. One site contributes 41 of the 59. Counts alone do not account for how often different changes arise. Our [gnomAD v4.1 check](../natural/README.md) also found eight copies of W30* among 151,886 called copies. This change predicts an early stop in A and a replacement in B. The counts cannot establish the health of carriers. |
| Did the brain measurements settle this? | [E091](../../experiments/E091.md) found no convincing intact A in 2,059,870 adult brain spectra. [E092](../../experiments/E092.md) recovered only 392 of 2,935 and 868 of 9,372 exact control assignments in the mass windows. These controls differ from A. The search cannot exclude A. One proposed ribosome signal near the end also [failed its position check](../../experiments/E089.md). |

The article reports a match in a ray and two close matches in sharks. Each printed interval in the reader update spans 127 letters if both ends count. A complete 42-group sequence plus its stop needs 129. The [fish comparison](../pondfish/README.md) confirmed that the reported intervals stop on the first letter of TGA. Including the other two letters reproduced the predicted sequences.

## Two different proposals for the end of A

The predicted sequence contains cysteine at positions 33 and 38 and histidine at 40. [Zinc binding](../../hypotheses/H033.md) would require evidence that zinc associates with the peptide at a specific site. [A disulfide bond](../../hypotheses/H034.md) would require evidence that sulfur atoms in two cysteines are linked. Conservation cannot establish either interaction. The shape of the molecule and the side of a membrane that the end faces remain unknown. Similarity to a known calcium pump regulator cannot identify a partner. Our [simulation control](../../experiments/E051.md) failed to recover the known contact pattern.

## Next use of public data

1. Start with the original spectra from [developing human neurons, PXD035950](../aneural/README.md). Add A and the longer prediction to the search. Check known short membrane proteins in the same samples. Compare competing sequences and estimate false matches. Check the first and last fragments separately.
2. Repeat the approach on the [brain fractions, PXD027456](../amembrane/README.md). Compare pellets and liquid with the same controls. Check direct spectra for the controls before interpreting an absent signal.

These are plans. The earlier searches of those studies used lists of possible proteins or published assignments. Fragments alone cannot establish the length or chemistry of a whole chain.

## Scope

We compared the public article with the linked reports. We did not repeat the HyPhy, WALRUS or TOGA2 analyses. The [separate tail check](TAIL.md) reuses earlier sequences. The SHA-256 of the article HTML we read was `aa4bd3d25092ddddd7f98c6a76043d58020bb93b521192064bd9ac62aca715b8`.

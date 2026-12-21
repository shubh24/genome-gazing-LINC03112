# Why we paused the rat studies

21 December 2026 UTC

**We paused further rat downloads and analysis.** We know which sequence to look for. The available measurements cannot tell us whether a rat cell releases the complete peptide or keeps it in a membrane. Repeating these searches would leave the same gaps.

A is a short set of RNA instructions that could produce a chain of 42 amino acids. Ribosomes read RNA in groups of three letters called codons. A read records the letters in a piece of RNA. The ends of a protected piece help us estimate where a ribosome sat. To identify the finished chain, we need a protein measurement.

## What the ribosome data show

[E122](../research/arattarget/README.md) found support for all six differences between the predicted rat and human chains. Before codon 35, the original method placed 18 of 36 different reads in the expected groups of three. After we checked the method against all available control reads, only two fragment lengths qualified. In this smaller set, 7 of 20 reads fit.

**E122, E125 and E126 reuse one rat hippocampus file, SRR9596299.** These are three questions about one sample. The hippocampus is a brain region. The original report of a peak at 35 used neurons grown in culture. We had only 0.69% of those untreated culture reads.

- [E125](../research/apause35/README.md) asked if the ribosome held aspartate at 35 while it received alanine at 36. Only one read in the full tissue analysis placed the ribosome exactly at the start of 35. Five estimates fell one letter before 36. All five shared one RNA fragment sequence. We cannot confirm a pause at either position.
- [E126](../research/adapairs/README.md) found no general increase for this pair in other rat genes. Its signal was 0.79 times that for aspartate followed by valine. This ratio cannot measure reading speed.
- [E127](../research/amouse35/README.md) used three runs from mouse cortical neurons. No fragment length passed the position checks. These data cannot settle the rat question.

## What the protein searches show

| Material | Result and limit |
| --- | --- |
| Rat hippocampus, intact chains [E118](../research/aratintact/README.md) | Two instrument files gave no convincing match. We could detect one small membrane protein. Its sequence suggests that it repels water less strongly than A. |
| Individual rat hippocampus cells [E120](../research/aratcell/README.md) | None of 566 reported masses fit the eight forms of A we checked. The list also missed most known forms from a second method on the same material. |
| Rat neuron cultures [E119](../research/aratpieces/README.md) | All 39 close masses fit only the first piece. None passed the sequence test. Two short, known membrane proteins also lacked direct assignments. |
| Rat hippocampus slices [E119](../research/aratpieces/README.md) and [E123](../research/aratslices/README.md) | The same 158 signals remain unidentified. All could fit the first ten amino acids by mass. The follow-up test also failed on two measurements of a known peptide. This limits what a failed test can tell us about A. |
| Rat brain material from the same paper as SRR9596299 [E124](../research/aratbiever/README.md) | **Retrieval paused before completion.** The search limit was 4,600 daltons. The predicted mass of intact rat A is about 4,745 daltons. All 115 matches within five parts per million fit only the first piece. The study assigned them to other sequences. We checked the fragment patterns of two candidates. Both favored the other sequences. We stopped with 113 unchecked. |

We cannot link the protein samples to the same animals as the ribosome sample. A close mass alone cannot identify a sequence. Even a confirmed first piece would leave the remaining 32 amino acids untested.

## What would justify another test?

- **For the pause**, obtain the original position rules and counts for each untreated culture. Check whether the same position repeats across cultures.
- **For the complete peptide**, use intact protein measurements that cover its mass and recover known short proteins that repel water as strongly as A. Look for fragments from both ends of the same chain.
- **For membrane association**, first identify A. Then compare membrane and soluble material from the same cells. Check known proteins in both fractions to verify separation.

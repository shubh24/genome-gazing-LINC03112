# E122 · Which peptide sequence should we search for in rat tissue?

21 December 2026 UTC. **Use the rat sequence.** Rat RNA fragments support all six differences from human A. The evidence that rat ribosomes read A in the expected groups of three depends on how we estimate their positions. This test cannot show that a cell releases a complete peptide.

The predicted rat chain has 42 amino acids. Each letter below represents one amino acid.

```text
MQPLVSPVTKALLVALFVFAILLILYVILWYICRDADCDHGL
```

![The six changes in the rat chain and three estimates of the reading frame](rat_reading.svg)

## What did we check?

We used the complete [SRR9596299 rat hippocampus run](https://www.ebi.ac.uk/ena/browser/view/SRR9596299). The hippocampus is a brain region. The experiment records short pieces of RNA that ribosomes protected. A read is a sequence from one such piece. The file contains 31,248,323 reads. [E008](../../experiments/E008.md) and [E072](../../experiments/E072.md) used this run. The extra reads come from the same sample.

A codon is a group of three letters in RNA. We hid each tested codon when we matched reads to the rat sequence. This allowed a different codon to pass the test. We then examined the three letters. We counted identical full reads once in the main results. Several reads can cover the same codon. A single read can cover several codons.

| Amino acid position | Human | Rat | Reads with rat result | Different full reads | Different start positions | Different reads under stricter rules |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| 3 | Serine | Proline | 14 | 11 | 7 | 5 |
| 5 | Isoleucine | Valine | 16 | 13 | 8 | 13 |
| 12 | Isoleucine | Leucine | 10 | 9 | 5 | 4 |
| 18 | Isoleucine | Valine | 5 | 5 | 3 | 5 |
| 36 | Valine | Alanine | 52 | 42 | 18 | 28 |
| 42 | Isoleucine | Leucine | 14 | 9 | 5 | 5 |

All accepted reads at these six positions specify the rat amino acid. At position 36, one read uses a different spelling for alanine. Each of the 42 codons and the stop signal has at least two different full reads with the expected result under the original rules. The stricter check loses coverage of the start codon. It retains support for all six differences. See [all positions](codons.csv) and [the stricter checks](sensitivity.csv).

**Important limit.** The sequence comes from overlapping short pieces. We cannot join these reads to prove that all 42 codons occur on one RNA molecule. A read that covers the last codon can come from a ribosome at an earlier codon.

## Does the full file change the reading result?

The reading frame specifies where each group of three letters begins. We estimated the position of each ribosome from the length of its protected fragment. We used known genes to check these estimates. We counted positions from codon 2 through 34 to keep the peak near codon 35 out of this test.

| File and rule | Expected frame | Shift of 1 letter | Shift of 2 letters | Total different reads |
| --- | ---: | ---: | ---: | ---: |
| First part, original rule | 11 | 4 | 7 | 22 |
| Remaining part, original rule | 7 | 4 | 6 | 17 |
| Full file, original rule | 18 | 6 | 12 | 36 |
| Full file, rule checked again on all control genes | 7 | 2 | 11 | 20 |

Three read sequences occur in both parts of this window. We counted each once in the full file. The original result stays at 50%. When we repeated the calibration on all control reads, only two of the original six fragment lengths passed. The offsets for those two lengths stayed the same. The smaller subset no longer favors the expected frame. It has only 12 different positions. This does not establish another reading frame.

With the original rule, 21 of 45 raw reads fit A before codon 35. Counting each occupied position once gives 10 of 22. Restricting the test to codons 2–27 gives 9 of 19 different full reads in A. The original rule places 11 different reads in the region of codon 35. Only two fit A there. At codons 40–42, both calibrations place two different reads at one position outside the expected frame. Neither calibration gives a position in A there. We cannot determine the exact site of a pause or whether translation reaches the end.

## What explains the different result at position 29?

The first search found 42 reads for leucine and seven for glycine. We investigated these seven after seeing the result. Six match the rat gene *Nnat* exactly. They each differ from A at four letters. *Nnat* encodes neuronatin. The remaining read has three differences from A at the start of the fragment. Its origin is uncertain. When we require three letters on each side of the codon and a better match to A than to *Nnat*, all 27 different reads favor leucine.

This check showed how another gene could produce an apparent match. It gives no evidence that neuronatin interacts with A. We did not check every gene in the rat genome. See [the seven reads](conflicts.csv).

## Records

- [Plan](PLAN.md), [methods and commands](METHODS.md), [sources and checksums](sources.csv)
- [Read selection](selection.csv), [all reading windows](windows.csv), [all reading positions](positions.csv), [per length](by_tag.csv)
- [Control estimates](calibration.csv), [control frames](controls.csv), [individual assignments](assignment.csv), [triplet calls](calls.csv)
- [Earlier predictions](../animalstarts/sequences.csv), [intact rat target](../aratintact/reference.csv), [predicted protein pieces](../aratpieces/masses.csv)

# E127 · Can mouse neurons resolve the proposed rat pause?

**No.** Three mouse samples gave RNA fragments that match the region. None gave reliable estimates of ribosome positions in our test. This result cannot show that a mouse lacks a pause. We paused this comparison with the [rat studies](../../docs/RAT_PAUSE.md).

The [rat reading test](../apause35/README.md) examined position 35. A ribosome that holds the chain at that position can receive the next amino acid at 36. The predicted sequence gives alanine in rat and valine in mouse. The mouse and rat references have the same three letters for aspartate on both sides. The [other rat genes](../adapairs/README.md) had very few examples of both exact sequences.

## What did we measure?

We checked 147,013,455 reads in the three resting Pan input runs of [GSE213023](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE213023). These were cultured mouse cortical neurons. The samples differ from the adult rat hippocampus and from the untreated rat culture data. We used the chromosome 7 sequence of C57BL/6J from E067. A lookup in a second reference, mm39, found no exact copy of the 129 letters or the 30 letters around position 36. We therefore searched the reads directly. This difference between references does not establish loss of A in a mouse.

| Study replicate | Reads with a 21-letter match | Exact reads after trimming | Different inserts | Of these, inserts covering all of codon 36 | Maximum possible inserts near positions 27–41 |
|---|---:|---:|---:|---:|---:|
| [1](https://www.ebi.ac.uk/ena/browser/view/SRR21503384) | 174 | 150 | 40 | 13 | 18 |
| [2](https://www.ebi.ac.uk/ena/browser/view/SRR21503376) | 118 | 102 | 23 | 7 | 9 |
| [3](https://www.ebi.ac.uk/ena/browser/view/SRR21503369) | 75 | 67 | 29 | 10 | 15 |

We count a different fragment start or length as a different insert. We cannot determine the number of original molecules. A read that covers position 36 does not tell us where the ribosome was. The exact search requires the reference letters. It cannot test whether the cells have a different sequence.

## Why did we remove five letters?

No full read matched the complete local sequence along its length. For reads of length 30–34 from known genes, each of the last five letters matched the reference about 23–25% of the time. The sixth letter from the end matched at least 99% of the time in each run. A label on the RNA could explain that difference. We do not know the origin of each extra letter. After seeing the first file we added a check that removed the last five letters. This exploratory check gave 319 exact matches in total.

## Why is the test inconclusive?

We used 3,777 known genes to check how well the method located ribosomes. No length passed both the start and reading checks in a run. This applies before and after trimming. The zeros in the calibrated counts mean that we could not assign positions. They do not show an absence of ribosomes.

We also let every trimmed insert have any position estimate 10–20 letters from its start. Even with this allowance, all three runs fell below our exploratory minimum of 20 different inserts near codons 27–41. At most five, two and two different inserts could place the ribosome within the three letters of codon 35. These are upper counts for the fragments we found. We cannot use them to compare delay times.

[Plan and changes](PLAN.md) · [Methods](METHODS.md) · [Coverage](coverage.csv) · [Control results](calibration.csv) · [Counts](summary.csv) · [Upper counts](bounds.csv) · [Offline check](check.py)

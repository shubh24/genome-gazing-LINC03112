# Do apes have different DNA around the A and B starts?

20 December 2026. Read the [plan](PLAN.md), [methods](METHODS.md) and [results by species](primary.csv).

**The two start regions in humans also occur in monkeys.** We found a different pattern near the end of A. That change can affect where B stops. It does not tell us which start a ribosome uses.

## What we compared

A and B are possible starts for translation. Translation is the process that reads RNA to make a chain of amino acids. We use DNA letters here. ATG in DNA corresponds to AUG in RNA. B is 106 bases before A in the human sequence. They are in different reading frames. This means that they divide the same letters into different sets of three.

The Kozak sequence is the region around a possible start. A ribosome can respond to letters near that start. We checked two key positions and the full 17 bases in each window. The A of ATG is +1. There is no position zero in these windows.

| Start | Human DNA from −10 through +7 | −3 | +4 |
|---|---|---|---|
| A | `CGCTGGGGCC ATG CAGT` | G | C |
| B | `AGCATTGCGG ATG CGGC` | C | C |

The usual favorable letters are A or G at −3 and G at +4. Human A has one of the two. B has neither. This comparison cannot give a rate of translation. The order of the starts can also matter. See [Kozak, 1986](https://doi.org/10.1016/0092-8674(86)90762-2).

## Results

We counted one DNA reference per species with a primary match. The groups share ancestors. They do not represent independent experiments.

| Group | Species with a match | Both full windows match human | Both pairs of key letters match human | Distance 106 | First B stop at +113 from A |
|---|---:|---:|---:|---:|---:|
| Great apes, including humans | 6 | 6 | 6 | 6 | 6 |
| Gibbons, including the siamang | 5 | 4 | 4 | 4 | 4 |
| Old World monkeys | 3 | 2 | 3 | 3 | 0 |
| New World monkeys | 2 | 1 | 2 | 2 | 0 |

The crab-eating macaque, sooty mangabey and capuchin (*Cebus imitator*) have the same 34 letters as humans. They also have the same spacing. The rhesus macaque differs only at B +5. The common marmoset differs only at A −7. All five monkeys have the same key letters as humans.

**The difference is farther along.** In these 11 apes, the 38th group of three letters in A is TGT. In all five monkeys it is TGC. Both specify cysteine. The predicted 42 amino acids of A are identical in all 16 species. But B can read the last letter of this group together with the next two letters. This gives TGA in the apes and CGA in the monkeys. TGA means stop. CGA specifies arginine. The offset +113 starts at the 114th letter of A.

Ten apes have the same first B stop as humans. That would give a chain of 73 amino acids. No B stop occurred before the end of the tested segment in the five monkeys. We do not know their final B lengths.

**One gibbon shows why the distance matters.** In the eastern hoolock gibbon, A has `CTGGGGACCA ATG CAGT`. Its −3 letter is C. B has the human window. It starts 107 bases before A. B now reads different groups of three. It reaches a stop at +22 from A after 43 amino acids. TGA at +113 is outside that frame. This result comes from one assembled DNA fragment. Errors in the repeated DNA near A could affect the spacing.

## Checks and limits

- Of 27 planned primary species, 16 gave a result. Six had no suitable named interval. Five had no match in the regions we checked. [Search results](status.csv) also include seven extra assemblies.
- [Additional checks](alternates.csv) include four Y matches and five older assemblies. The four Y matches agree with their X partners on both windows, spacing and stop. A zero in the Y column can also mean that we did not test Y.
- Older chimpanzee, gorilla and rhesus assemblies agree with the primary results on both windows, spacing and stop. The older green monkey reference has both human windows and CGA. The older pig-tailed macaque has two ATGs at −100 and −95. The aligned one at −95 gives a stop at −59. These two monkeys had no primary match. They do not enter the main counts.
- Eight shared species agree with [E002](../evolution/report.md) on the 129 letters, distance and first B stop in this region. The human sequence and some assemblies are reused. The three targeted gibbon locations came from the wider Cactus alignment. Those comparisons use some of the same data.
- These DNA records cannot establish which sequences occur together in mature RNA. They do not measure start use, production of either peptide or a function. The shared stop could also result from a single inherited change. A selective advantage for B remains unproven.

A useful next comparison is between human cells and cells from one of the three monkeys with identical start windows. First confirm that the same RNA contains both starts. Then look for direct evidence of each start and of reading through the human B stop position.

# Do the short sequences at A and B distinguish apes?

20 December 2026. This calculation uses the earlier sequences from [E002](../../experiments/E002.md). It compares them with a model fitted to published measurements in mouse cells. We did not measure how often a ribosome starts at A or B in any animal.

**The short start sequences did not separate the apes from the monkeys in this comparison.** All four apes and three monkeys had exactly the same 11 letters at A and exactly the same 11 letters at B. The model therefore gives them identical pairs of scores. The stop sequence of B differs between those groups.

## Human results

A Kozak sequence consists of the letters around a possible start. Here we use six letters before ATG and two after it. DNA uses T where RNA uses U. We count the first A in ATG as +1. The letter before it is −1.

| Site | Sequence in reading order | −3 | +4 | Model score and 95% interval | Percentile |
|---|---|---|---|---:|---:|
| A | GGGGCC ATG CA | G | C | 92 (85–101) | 73.5 |
| B | TTGCGG ATG CG | C | C | 50 (46–54) | 12.8 |

The simple check looks for A or G at −3 and G at +4. A has one of those features. B has neither. The [published model](https://doi.org/10.15252/msb.20145136) also gives A the higher score. Its scale is relative. The percentile compares a score with all 65,536 possible contexts in the table. A percentile of 73.5 does **not** mean that 73.5% of ribosomes start there.

The model compares each start in isolation. In the long human RNA a scanning ribosome encounters B before A. The model cannot tell us how many ribosomes reach A. It also leaves out the rest of the RNA, cell type and experimental treatment. The [human signal near B](../initiation/README.md) can coexist with a lower score for B. Neither test establishes the rate of protein production.

## Other mammals

The earlier [alignment](../evolution/report.md) supplied 13 different mammals with a usable A and an aligned ATG before it. We counted human once. We kept the 10 with the human spacing of 106 bases together.

| Animals | Number | A model score | B model score | Human B stop in the same place |
|---|---:|---:|---:|---|
| Human, chimpanzee, orangutan, gibbon | 4 | 92 | 50 | Yes |
| Green monkey, sooty mangabey, capuchin | 3 | 92 | 50 | No |
| Walrus and Arctic ground squirrel | 2 | 92 | 51 | No |
| Dog | 1 | 92 | 47 | No |

Both tests favored A in all ten comparisons. The dog B context has another ATG in its preceding six letters. The authors excluded such sequences from model training. If we omit the dog, all nine remaining comparisons give the same ordering. The differences of a few points between B scores do not establish a difference in use. An absent human stop can mean that reading continues beyond the available sequence.

Three other mammals in the [complete table](pairs.csv) have an aligned ATG at a different distance. The killer whale has 86 letters between start positions, the pig-tailed macaque has 95 and the night monkey has 102. Their upstream reading differs from the human arrangement. The pig-tailed macaque also has an extra ATG in the preceding six letters. At that shifted position both sites have one conventional feature, but the model gives A the higher score. For the other two, both tests favor A.

These are selected sequences. We cannot use them to estimate how often a species has B. Related species inherit DNA from shared ancestors. Matching scores across related animals are not independent measurements.

## Which values were measured?

[Noderer and colleagues](https://pmc.ncbi.nlm.nih.gov/articles/PMC4299517/) varied the letters around a reporter start in mouse cells. A reporter produces a measurable signal. The published Table S2 gives **model estimates** for all contexts. The study also tested 79 sequences individually for Figure 4. None of the six different contexts in our comparison occurred among those 79. We found no individual measurement for them in that source.

We compared the model against those 79 measurements. The squared correlation was 0.831. This closely matches the reported result of 0.83. Some individual measurements differ appreciably from the scores. The [two-feature groups](groups.csv) have overlapping ranges.

A [later study](https://doi.org/10.1093/nar/gkx1114) provided no independent AUG results in its sequence table. All 9,216 entries have other start signals. The authors used values from the earlier study for comparisons with AUG.

[Plan](PLAN.md) · [Methods](METHODS.md) · [Scores](contexts.csv) · [Control checks](validation.csv) · [Later table](second_study.csv)

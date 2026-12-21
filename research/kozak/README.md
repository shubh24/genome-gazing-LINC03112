# Do apes have different start signals at LINC03112?

20 December 2026 · [Plan](PLAN.md) · [Methods](METHODS.md) · [Counts](clades.csv) · [Results by species](paired.csv)

**Many monkeys have the same two start signals as humans. The clearer difference is where B would stop.** We compared reference DNA. We did not measure how often cells read either sequence.

## Which start comes first?

A cell can make different RNA copies of this gene. Here we consider a copy that contains both possible starts for a ribosome. A ribosome reads RNA in groups of three letters. Where it starts determines how it divides the letters into groups. The start of the RNA copy is a separate question.

A scanning ribosome encounters **B first**. A begins 106 letters later. If the ribosome passes B, it can reach A. If it starts at B and continues, it reads across the A start in a different group of three.

A **Kozak sequence** is the set of letters around a possible start. They can affect how easily a ribosome recognizes that start. We print the DNA letters in reading order. ATG in DNA corresponds to AUG in RNA.

| Site | Human DNA near the start | Third letter before ATG | First letter after ATG | Model score |
|---|---|---|---|---:|
| B, first | `TTGCGG ATG CG` | C | C | 50 |
| A, 106 letters later | `GGGGCC ATG CA` | G | C | 92 |

At the first position shown, A or G usually helps recognition. At the second, G usually helps. A has one of these features. B has neither. The [published model](https://pmc.ncbi.nlm.nih.gov/articles/PMC4299517/) also gives A a higher score in isolation. The scores are relative values. They cannot give the percentage of ribosomes that start at each site.

The [human neuron study](../initiation/README.md) gave a clearer signal near B. It measured ribosome fragments in cells. The model considers one isolated start at a time. We still do not know how many ribosomes pass B or how many continue to read A or B.

## What was the same across mammals?

We found 334 reference sequences with an intact A in the [large comparison](../kozak_mammals/README.md). Of these, 252 had a complete interval and an aligned ATG at B. We used the 195 with the human spacing for the table. A missing ATG or missing DNA could prevent a comparison. The sample cannot estimate the frequency of B in all mammals.

| Group | References | Both key letters match at each start | All 11 letters match at each start | All 17 letters match at each start | First B stop in human position |
|---|---:|---:|---:|---:|---:|
| Apes, including humans | 17 | 17 | 17 | 17 | 17 |
| Old World monkeys | 73 | 73 | 71 | 65 | 0 |
| New World monkeys | 44 | 42 | 39 | 29 | 0 |
| Other primates | 9 | 9 | 0 | 0 | 1 |
| Other mammals | 52 | 51 | 2 | 0 | 4 |

Thus **94 of 117 monkeys** match all 34 letters around the two starts. The shorter 11-letter signals match in 110 monkeys and two fruit bats. The model ranked A higher in all 195 pairs. Removing the old dog reference with an extra ATG left 194 of 194. The [score lookup](lookup.csv) contains only 11 distinct sequences across both sites. Repeated scores are expected.

The result also holds in a [single alignment](https://genome.ucsc.edu/cgi-bin/hgTrackUi?db=hg38&g=cons447way). In this subset, all 14 apes and 90 of 112 monkeys have both 17-letter matches. All 14 apes and none of the 112 monkeys have the human B stop. The same animals appear in the main table. Counts from these checks must stay separate.

## One letter in A changes the predicted end of B

![Human and green monkey DNA encode cysteine at A position 38. The same DNA gives a B stop in humans and arginine in the green monkey.](overlap.svg)

The human and green monkey references have the same predicted 42 amino acids in A. The [five letters in the diagram](example.csv) show why letter 114 matters. A reads letters 112 to 114. B reads letters 114 to 116. The same letter can have two effects.

* A reads TGT or TGC. Both specify cysteine.
* B reads TGA in humans. That would end B after 73 amino acids. In the green monkey, B reads CGA. That would add arginine. We did not locate the final B stop in the monkey.

The Sunda slow loris, pig, Chacoan peccary, Indian flying fox and Bonin flying fox also have the same predicted first B stop as humans. The same length does not imply the same amino acid sequence or a shared function. Relatives can inherit a single change. These counts cannot establish natural selection on B.

## Important checks

- [Separate primate genomes](../kozak_apes/README.md) confirmed both human start regions and spacing in bonobo, chimpanzee, gorilla, both orangutans and siamang. The eastern hoolock gibbon reference has a spacing of 107. Its reading of B would end after 43 amino acids. Some alternative genome versions disagree on spacing.
- [Other mammals](../kozak_outgroups/README.md) confirmed the human key positions in cat and a recent dog reference. Mouse and rat lack ATG at that exact distance. The two dog references differ at B. These checks reuse some species and references from the larger comparison.
- [Reporter study](../kozak_measure/README.md) checks gave a squared correlation of 0.831 between model scores and 79 individual measurements. None of the 11 distinct sequences in the wider comparison occurred among those 79. A second study had no independent AUG measurements in its sequence table.
- [Genetic code](second.csv) constrains the first letter after ATG. That letter also begins the second amino acid instruction. In all 195 pairs, replacing it with G would change the predicted second amino acid at that start. This can help explain why a favorable G is absent. It cannot establish that either peptide has a function.

## Why birds and fish matter

[Anthropic’s conjecture](https://conjectures.claude.com/genome-gazing/25) concerns the 42 amino acids of **A** across many branches of jawed vertebrates. The term includes mammals, birds, amphibians and jawed fish. B is a separate question about an overlapping reading. The conjecture does not require B in every animal.

We repeated the comparison at three [previously identified sites](../animalstarts/sequences.csv). We compared the 42 groups of three DNA letters that specify amino acids. We left out the stop.

| DNA source | Different groups from human | Changes that preserve the amino acid | Matches out of 42 | A at −3 and +4 | DNA where human B starts |
|---|---:|---:|---:|---|---|
| Chicken | 10 | 10 | 42 | G and C | GCT |
| Zebrafish chromosome 1 | 29 | 29 | 42 | A and C | GCA |
| Zebrafish chromosome 9 | 19 | 18 | 41 | G and C | TTC |

The [new counts](birds_fish.csv) reproduce the 29 changes in one zebrafish copy. The predicted amino acids can stay the same when much of the DNA changes. None of these three sites has ATG at the human B distance. Different upstream starts remain possible.

There is another reason to examine these animals. In an [adult chicken brain RNA](../animalstarts/README.md), A and later parts of DHRSX occur in the same message. Reading A first could change how much DHRSX the cell makes. [Earlier research](https://www.nature.com/articles/s41598-020-73307-6) studied this type of RNA arrangement. Anthropic reports that some cod and eel relatives retain A even where a nearby copy of *dhrsx* appears lost. This weakens the idea that A serves **only** to control that nearby gene.

We did not repeat the cod and eel search or the full survey of 706 nonprimate species. The comparison supports preservation of the amino acid sequence. It does not establish that cells release a stable peptide. A chain that acts only while the ribosome makes it could also have a conserved sequence.

## What to check next

Look for **RNA that contains both starts** in comparable human and monkey neural cells. A full RNA record can show whether the ribosome would encounter B. Then check ribosome data for reading in groups of three along B. The most useful comparison is near and beyond the human stop. The green monkey and human have identical start regions and different B instructions there. A difference between species would still have other possible causes.

[All comparisons](../kozak_mammals/species.csv) · [Kozak scores](groups.csv) · [Wider set of windows](site_groups.csv) · [Open questions](../../ROADMAP.md)

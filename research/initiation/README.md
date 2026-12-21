# Where do human neuron ribosomes start reading?

20 December 2026. **We found a signal near the start of B. We cannot say that neurons prefer B or that they finish either peptide.** We also found a weaker clue for A when we looked inside the region that the two recipes share.

The question concerns translation. A ribosome reads an RNA message in groups of three letters. A and B use different groups. B starts 106 letters before A. The start of an RNA copy and the start where a ribosome reads that copy are different positions.

## What we tested

The [study by Duffy and colleagues](https://pmc.ncbi.nlm.nih.gov/articles/PMC10198132/) used human neurons grown in culture. Harringtonine causes ribosomes to collect near places where they start reading. The researchers used a solvent for comparison. We used the six-hour KCl samples. We counted short RNA fragments that the ribosome protected. These fragments are called footprints.

We downloaded all six ribosome files and six corresponding RNA files from [GSE180240](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE180240). The ribosome files contain 1,147,686,144 reads. The RNA files contain 126,873,571 reads. All 12 sizes, MD5 checksums and read counts matched. This is a new calculation on an existing study. [E057](../../experiments/E057.md) describes the overlap. The earlier partial data came from two different runs in that study.

## Signal near each proposed start

We first tested 1,154 known genes on chromosome 19. Among matched fragments in the main length range, 4.0% to 4.8% fell near known starts in the three solvent samples. In treated samples the range was 17.7% to 28.6%. This confirms that the treatment gave a detectable signal in each file. See [the controls](profiles.csv).

The main test used 27 to 30 aligned letters. The counts include positions up to two letters on either side of each proposed start.

| Site | Three solvent samples | Three treated samples | Result under the [screening rule](PLAN.md) |
|---|---|---|---|
| A, the conserved 42 amino acid recipe | 0, 0, 0 | 0, 1, 0 | Insufficient evidence |
| B, the overlapping 73 amino acid recipe | 0, 0, 2 | 0, 5, 8 | Passed |
| Earlier possible 26 amino acid recipe | 0, 0, 0 | 0, 0, 0 | Insufficient evidence |

Twelve of 13 treated B reads fell at the estimated start. None fell in the 20 flanking positions. A change of one letter in the position estimate can change the exact count. We use the five-base window to limit this effect. See [each sample](windows.csv) and [pooled comparisons](calls.csv). The three repeats are from one experimental system. They are not three independent people.

### What makes the B result uncertain?

- **Repeated reads.** The 13 treated reads reduce to seven different pairs of ends if we count each pair once per sample. Only four combinations remain if we combine samples. We cannot determine the number of independent molecules. Identical ends can also result from different ribosomes starting in the same place.
- **Different fragment lengths.** With 24 to 35 letters, the result was 13 treated and four solvent reads near B. With 24 to 38 letters, it was 16 and four. The [separate analysis of fragment beginnings](audit/README.md) found a signal near B in all three treated samples. It used the same data.
- **The treatment affects many genes.** Per 100 million reads the main B count rose from 0.35 to 2.24. Many known starts also had more reads. Per 1,000 reads at known starts, B went from 1.06 to 1.39. In the wider 24 to 35 range, this last comparison changed direction. The treatment helps locate a start. It cannot measure a specific increase in the production of B. See [the sensitivity checks](sensitivity.csv).
- **A could be missed.** The software kept 23 of 24 simulated A fragments and 24 of 24 B fragments in the main range. This checks the code under ideal conditions. It does not measure the chance that an experiment captures A in a cell.

## What happens after a ribosome starts?

The [main frame test](frames.csv) had only five usable control fragments in the overlap. Two fit A, two fit B and one fit the third grouping. This cannot identify a preferred recipe.

In the wider length range, 15 of 22 fit A, four fit B and three fit the third grouping. After we counted each pair of ends only once per sample, these numbers became 11, four and three. The first two samples favored A. The third favored B. The signal depends on the length range and the sample. A read at the B start cannot tell us what happens to that same ribosome later. We have no evidence here for a change of frame by an individual ribosome.

## Could RNA amounts explain the result?

We checked the [six matching RNA files](rna.csv) after seeing the ribosome result. Each group had 38 reads matching the first section of the RNA. These totals are 0.64 per million in solvent and 0.56 per million in treatment. The two groups had 18 and 11 matches over A. A window around the B start had zero and three. These counts are too small to estimate the supply of RNA at B. The available reads give no clear evidence for a large general increase in this first section. They cannot establish equal RNA abundance.

## Decision

Give B more attention as a possible human start. Keep A as the leading conserved recipe. The two observations can occur together. A ribosome can start at B on one RNA molecule and another can start at A on a different molecule. Neither start proves that a complete peptide survives. We cannot test a change across developmental stages with this single stage.

The next useful comparison is an independent set of human neurons with enough data at both starts and inside the shared region. Test A and B in the same samples. Require evidence for which RNA beginnings are present. Check the amount of each RNA version and the ability to recover both starts. Compare untreated cells with cells that have a different level of activity.

[Methods and reproduction instructions](METHODS.md) · [Additional position check](audit/README.md)

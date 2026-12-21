# Do other animals use the same RNA and peptide starts?

20 December 2026. We compared mouse, rat, zebrafish and chicken. A is the 129-letter recipe that can specify a chain of 42 amino acids and a stop. B is the overlapping human recipe. It starts 106 letters before A. A start in DNA is a possible signal. Only a ribosome can read the signal to make a peptide.

**We found a clear developmental change in zebrafish RNA.** In the first 11 stages, no sample had signal over A on chromosome 1. In the last four stages, 18 of 20 samples had signal. The study used whole embryos and larvae. These data cannot tell us whether the change occurred in neurons.

**The human B start is absent at the same distance in all five animal sequences.** The two zebrafish copies count separately. The data support a role for A across species. Other starts can occur farther away.

## 1. Compare the DNA

| Animal and reference region | Matches among the 42 predicted human amino acids | ATG starts in the 129 letters before A | Earlier start in that interval can read into A |
|---|---:|---:|---|
| Human X | 42 | 1 | Yes, B |
| Mouse chromosome 7 | 39 | 0 | No |
| Rat chromosome 20 | 36 | 0 | No |
| Chicken chromosome 1 | 42 | 0 | No |
| Zebrafish chromosome 1 | 42 | 1 | No |
| Zebrafish chromosome 9 | 41 | 1 | No |

In both fish copies, the nearby earlier reading ends before A. An extended search found other possibilities. The two chromosome 1 RNA models with A permit an earlier start 180 letters before A. It uses the same grouping of three letters as A. In the chromosome 9 models, a start 194 letters before A can read into A in a different grouping from human B. We have no evidence here that ribosomes use these earlier signals.

The [original comparison](../../LINC03112.md) used the chromosome 9 zebrafish copy. The chromosome 1 copy explains how a second sequence can specify exactly the human amino acids. The [two chromosome 1 models with A](models.csv) include it in the first section of the RNA for the gene *dhrsx*. A third model starts later and lacks A. An annotation predicts a possible RNA structure. The number of models gives no estimate of abundance. See [positions and reading starts](sequences.csv).

## 2. Look for a physical copy of the RNA

A cDNA clone is a DNA copy made from an RNA. We checked eight public records that align to at least one letter of A. Four match the full 129 letters of the corresponding species. They come from three clones.

- **Chicken.** The [adult brain clone BX950546.2](https://www.ncbi.nlm.nih.gov/nuccore/BX950546.2) contains the complete chicken A sequence at bases 98–226. Its first standard start is A. The predicted chain matches all 42 human amino acids. Six later sections start at the same bases as the six later sections in the chicken DHRSX model. The [second record](https://www.ncbi.nlm.nih.gov/nuccore/BU371075.1) is from the same clone. This is one observation. It supports a connection between A and DHRSX in chicken. It cannot establish a regulatory effect or the same RNA structure in humans.
- **Zebrafish.** [EB857143.1](https://www.ncbi.nlm.nih.gov/nuccore/EB857143.1) from a day-one embryo contains the complete chromosome 9 sequence. [EB855562.1](https://www.ncbi.nlm.nih.gov/nuccore/EB855562.1) is another record of the same clone. The chromosome 1 brain record [EB941837.1](https://www.ncbi.nlm.nih.gov/nuccore/EB941837.1) covers only 43 of the 129 bases.
- **Rat.** The reverse complement of [CV116116.1](https://www.ncbi.nlm.nih.gov/nuccore/CV116116.1), from pooled testis, contains all 129 bases. Its orientation and tissue limit the interpretation. A dorsal root ganglion record covers only 25 bases.

None establishes that the entire natural RNA began at the first base of the clone. See [alignment checks](alignments.csv) and [clone checks](clones.csv).

## 3. Measure developmental RNA in zebrafish

We examined all 88 pairs of strand tracks in [PRJEB12982](https://elifesciences.org/articles/30860) from [DANIO-CODE](https://danio-code.irb.hr/). A pair represents two views of the same sample. We counted samples with any signal on the strand of A. We grouped consecutive stages after inspection. The [full table](fish_stage.csv) shows all 18 stages.

| Stage range | Samples | A on chromosome 1 | A on chromosome 9 | Later section of *dhrsx* shared by the chromosome 1 models |
|---|---:|---:|---:|---:|
| One cell through 20–25 somites | 54 | 0 | 2 | 35 |
| Prim-5 through Prim-25 | 14 | 3 | 1 | 11 |
| Long-pec through day 5 | 20 | 18 | 12 | 19 |

Three checks support the chromosome 1 observation.

1. The opposite strand had no signal over A in any of the 88 samples.
2. When we required coverage at 100 of the 129 bases, the counts were 0, 1 and 13. With all 129 bases, they were 0, 0 and 9.
3. Among samples with at least 100 bases covered in the shared section, A had some signal in 0 of 12, 2 of 8 and 14 of 16. This reduces concern about low coverage across the whole gene. Changes in read depth and cell composition can still affect the result.

The two fish copies share no exact stretch of 15 letters. This helps distinguish them. We did not verify the original read assignments across the genome. A signal over every letter can come from many short reads. It cannot establish a complete RNA molecule or the percentage of copies with A.

In four separate brain studies, the 31 tracks labelled brain covered all 129 bases in 31 cases on chromosome 1 and 24 on chromosome 9. These tracks lack strand information. They are different samples from the developmental series. They provide no estimate of a change from embryo to adult. See the [summary](fish_summary.csv) and [individual measurements](fish_rna.csv).

## 4. Check where copying starts in zebrafish

We examined 16 files from the [RNA start study](https://genome.cshlp.org/content/23/11/1938). CAGE measures capped RNA ends. A cluster is a group of starts that passed the source study's filters.

We found a cluster on the correct strand near the later *dhrsx* start without A in 13 files. We found none near either model with A. A more sensitive check found some signal in four files near the chromosome 1 start with A. They were all from later embryonic stages. Two files had signal near the chromosome 9 starts. The signal files lack a separate strand label. This is insufficient to establish a change in the use of either RNA start. See [the control and all stages](fish_cage.csv).

## 5. Check the beginning of mouse RNA

All six [previously selected long reads](../othercells/mouse_long.md) with the full A interval and two joins appear to align from three G letters before A. The reads have four or five G letters immediately before A. A repeated sequence from the library preparation could account for part of this match. The precise natural start remains unknown.

In a [separate study of mouse cells](../mouse/report.md), four pairs from one neural precursor sample contained ten exact genomic letters before A and the first 21 letters of A in one read. This supports a longer beginning in at least some RNA. It cannot measure how often this occurs or establish a change in start use. See [short reads](mouse_short.csv) and [long read ends](mouse_ends.csv).

## 6. Check which groups of three letters rat ribosomes read

We reanalysed [four earlier partial files](../pause/report.md). We excluded the proposed peak at position 35. In the file with the most data, 11 of 22 different calibrated fragments fit A. The other two groupings had four and seven. In the other three files, the counts for A were 1 of 4, 1 of 2 and 0 of 0. Known protein sequences favoured the expected grouping in every file. The rat data cannot establish a consistent preference. The two other groupings do not establish B. We found no standard rat start at the human B position. See [all frame checks](rat_frame.csv).

## What could settle the comparison?

Check complete chromosome 1 fish RNAs in the same neural cell type at early and late stages. Require an intact beginning, the whole first section and its connection to the downstream section. Count both versions in each sample. Compare ribosome positions at the earlier possible start and at A. The present data do not establish a conserved neural switch or a completed peptide.

[Methods, reproduction instructions and limits](METHODS.md) · [Initial plan and later checks](PLAN.md)

# Does the signal near B depend on fragment length or repeated reads?

20 December 2026. This check uses the same six human neuron libraries as the [main test](../PLAN.md). See the [audit plan](PLAN.md). We saw preliminary results for four runs before this check.

**The signal near B remains when we ignore the uncertain ends of the fragments.** We cannot conclude that the cells prefer B. The number of distinct positions is small. These data do not show whether a ribosome completes either peptide.

## Results

We used the first 24 matching bases after removal of three extra bases. We measured the typical distance from each fragment beginning to the ribosome on known genes. We counted results within two bases of each proposed start. The three entries in each column are the three libraries in order. The samples are from the same study.

| Measurement | Solvent | Harringtonine |
|---|---|---|
| Reads near B | 0, 2, 4 | 3, 7, 11 |
| Distinct beginnings near B | 0, 2, 1 | 2, 2, 2 |
| Reads near A | 1, 0, 0 | 1, 2, 0 |
| Distinct beginnings near A | 1, 0, 0 | 1, 1, 0 |
| Reads near the earlier start at −339 | 0, 0, 0 | 0, 0, 0 |

All 21 treated reads near B came from six positions counted separately by library. Only one treated read was in the surrounding 20 bases. A repeated beginning can come from copies of a single fragment or from different ribosomes. Counting it once can remove real signal. Counting all copies can overstate the evidence. The two methods use separate estimates of the ribosome position from known genes.

The treated total near B remained 21 when we required 21 or 27 matching bases. It also stayed at 21 when we applied a fixed distance of 12 or 13 bases. The **exact** count at B changed from 18 to one with that one-base shift. Thus the evidence identifies a small area better than one precise base. See [peak counts](peaks.csv).

Known genes showed the expected treatment effect. In control genes held aside, 21.5% to 23.6% of treated reads were near known starts. The range in solvent was 3.7% to 4.6%. The difference persisted for distinct beginnings. See [control results](offsets.csv).

## How did the ribosomes read the overlap?

A reading frame is a way of grouping RNA letters in sets of three. In the solvent libraries, 15 of 23 reads in the overlap fitted A. Four fitted B and four fitted the third frame. A had seven of eight reads in the first library, seven of ten in the second, and one of five in the third. The third library had three reads consistent with B. After we counted each beginning once, the first two libraries failed the frame control. We cannot combine these sparse observations to determine which complete product the cells make. See [frame results](frames.csv).

## Method and limits

1. Use the six [GSE180240](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE180240) runs SRR19165065–67 for solvent and SRR19165068–70 for treatment. The [file table](../files.csv) supplies the original checksums. Use the main GRCh38 search outputs. This check reuses their candidate selection and genome comparison. It cannot recover a fragment absent from that search.
2. Match bases 4 through 27 of the raw read to the forward RNA sequence. Check lengths 21 and 27 in addition to 24. Keep the original locus exclusions for the first 21 bases. Matching the X and Y copies is allowed at this locus. A short fragment can pass if an added A matches the reference. A mismatch can exclude a real fragment.
3. Use the first, third and other odd-numbered chromosome 19 control genes in the sorted reference list to estimate the distance. Use the 577 even-numbered control genes to check it. Select the most frequent distance from 10 to 15 bases. Break ties by proximity to 12 and then by the lower number. Repeat with a fixed distance of 12 or 13. The central window includes five bases. The two flanking windows each have ten bases. Run this procedure separately for reads and for one observation per gene and position per library. The [position table](beginnings.csv) uses A as zero.
4. Estimate the most frequent frame in the training genes at positions +32 through +170. Choose its matching distance closest to the start estimate within 9 to 16 bases. Require at least 100 observations and 50% agreement in the held genes. Show all rows for transparency. Only rows with phase_pass equal to 1 qualify. Check A positions +9 through +103 in the shared region. The B start at −106 gives remainder 2 when divided by three.
5. The same positions can appear across libraries. We have no independent marker for each physical molecule. The treatment can change how long ribosomes remain at a site. Relative peak heights do not measure production of finished peptides.

## Reproduce

Use Python 3.11 or later in this directory. Replace the example path with the main test's local work directory. It must contain refs.tsv, locations.tsv and the six complete .hits files. Run the second command alone for an offline check of the saved counts.

```sh
python3 test_ends.py /path/to/initiation-240
python3 check.py
```

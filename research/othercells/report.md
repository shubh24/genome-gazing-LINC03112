# Does the same RNA change occur in other cell types?

The RNA marker increased as human neural precursors developed into neurons. The marker decreased as human stem cells developed into liver-like cells or fat cells. The increase is not a general feature of all cell development. The available data do not show that only neurons have this change.

## Neural development

The [H1 study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE56785) started with neural precursors. All three day 18 cultures had higher marker rates than all three day 0 cultures. These cultures came from one cell line. They do not represent three independent donors.

| Day | Cultures | Mean marker rate | Mean rate of all joins into this site | Marker reads / all join reads |
|---:|---:|---:|---:|---:|
| 0 | 3 | 16.4 | 21.0 | 15 / 19 |
| 1 | 3 | 30.0 | 32.2 | 42 / 45 |
| 2 | 3 | 55.1 | 63.6 | 39 / 45 |
| 4 | 3 | 68.3 | 79.8 | 94 / 110 |
| 5 | 2 | 48.9 | 51.8 | 61 / 65 |
| 11 | 3 | 42.8 | 45.7 | 91 / 97 |
| 18 | 3 | 70.8 | 81.8 | 112 / 130 |

The marker increased 4.32 times from day 0 to day 18. The combined rate increased 3.89 times. The share changed from 79% to 86% and fluctuated between stages. Most of the increase follows the increase in all joins. This result gives little evidence for a large switch at this stage. Other studies can differ in cell lines and development schedules.

## Matched stem cells, liver-like cells and fat cells

The [metabolic study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE90749) included 68 cell lines from 34 people. We matched the exact cell line labels and combined two fat cell runs for 2098A.

| Cell type | Mean marker rate | Mean rate of all joins | Marker reads / all join reads |
|---|---:|---:|---:|
| Induced pluripotent stem cells | 3.82 | 8.61 | 113 / 247 |
| Liver-like cells | 0.15 | 1.74 | 5 / 52 |
| White fat cells | 0 | 1.25 | 0 / 28 |

The marker rate decreased in 40 lines, stayed equal in 27 and increased in one after liver differentiation. It decreased in 40 and stayed equal in 28 after fat differentiation. Total joins also decreased. A smaller marker share is possible. Only one liver pair and no fat pair had at least five joins at both stages. The data are too sparse to determine a change in the share per line.

## Other studies

- [Blood cell development](https://www.ebi.ac.uk/ena/browser/view/SRP140509) had no marker reads among 180 joins in 20 runs across four groups. Other joins were readily detectable.
- [Skeletal muscle development](https://www.ebi.ac.uk/ena/browser/view/SRP191503) had 6 of 22 joins in the OCT4 group and 0 of 9 in myotubes. The counts are small.
- [Heart cell development](https://www.ebi.ac.uk/ena/browser/view/SRP152979) had 4 of 15 at day 0 and 8 of 13 at day 80. The marker rate increased from 3.77 to 7.34. [Another heart study](https://www.ebi.ac.uk/ena/browser/view/SRP126289) had a much lower marker rate in heart cells. Different cell sources and low counts prevent a firm conclusion.
- [Retinal differentiation](https://www.ebi.ac.uk/ena/browser/view/ERP104602) showed the marker in all six unaffected day 150 PR samples. The fraction was 20 of 52 joins, compared with 50 of 99 in unaffected induced stem cells.

## Calculation and limits

Rates are matching reads per 100 million sequencing spots from the same run. A spot is a sequenced fragment. Each run has equal weight in the mean unless two runs share a line and stage in the metabolic study. The fractions pool counts. Compare changes within studies. The results come from selected public studies with useful cell labels and measurable joins. These descriptive comparisons do not control for all sample quality differences.

The [Snaptron query](https://snaptron.cs.jhu.edu/srav3h/snaptron?regions=chrX:2567293-2567294) provided all negative-strand joins at chromosome X position 2,567,293. The marker uses the other endpoint at 2,583,843. The same join can occur in a shorter RNA that lacks the recipe. No count measures how many complete RNA molecules contain the 129 letters. All joins at this site provide only an estimate of shared RNA. Neither rate measures the speed of RNA production, translation or peptide activity.

Run python3 matched.py in this directory to reproduce the tables from summary.tsv. It also runs compare.py. To recreate the study screen, save the Snaptron query as nearby.tsv and the [sample table](https://snaptron.cs.jhu.edu/data/srav3h/samples.tsv) as samples.tsv. Run python3 process.py first. The screen covered 316,449 indexed runs. The selected studies contain 430 runs. See neural.csv, matched.csv, comparison.csv and runs.csv.

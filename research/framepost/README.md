# Did earlier PhyloCSF tables contain the reading frame of A?

20 December 2026. **Yes.** Both public human tables contain a region that covers all 42 amino acid instructions of A in the correct reading frame. The best matching rank was 15,033. All matches were outside the first 1,000.

PhyloCSF compares animal DNA for patterns typical of protein coding. A reading frame specifies which letters form each group of three. Our test asked whether a predicted region includes these groups on the correct DNA strand. It did not require the same start and end.

| GENCODE version | Chromosome | Published rank | Reading | Groups covered |
|---|---|---:|---|---|
| 23 | Y | 33,946 | A | 1–42 of 42 |
| 23 | X | 43,806 | A | 18–42 of 42 |
| 27 | X | 15,033 | A | 1–42 of 42 |
| 27 | Y | 18,912 | A | 1–42 of 42 |
| 27 | X | 34,071 | B | 1–23 of 73 |

The B match spans 69 of its 219 coding letters. It ends before A starts. It provides no evidence for B in the part that overlaps A or for the predicted B stop. The other nine regions overlap the DNA but do not match either reading frame. The X and Y entries cover a shared region. The two table versions also reuse data. These counts do not represent separate biological experiments.

## What the ranks mean

[Mudge and colleagues, 2019, page 4](https://compbio.mit.edu/publications/Mudge_GenomeResearch_19.pdf#page=4) describe 658 groups of regions containing the top 1,000 candidates. Their review also targeted long intergenic RNA models with a candidate of **any rank**, some regions between genes through rank 2,200 and other selected groups. We checked public ranks only. We cannot tell whether the authors examined this specific site. The overlap cannot establish the exact peptide boundaries, production of a finished peptide or its function.

## How to check

[scan.py](scan.py) reads the [two Broad Institute tables](sources.csv) for GRCh38. They have 73,812 and 51,479 data rows. The [14 selected records](regions.csv) overlap positions 2,584,026 to 2,584,260 on X or Y. Both ends count. A starts at 2,584,154 and B at 2,584,260. Both run towards smaller coordinates. We excluded the stop triplets from the overlap counts. A frame match requires overlap on the minus strand and the same grouping of three letters. Scores and ranks apply to each published region, which can extend beyond the proposed sequence.

Use Python 3.11 or later and curl in this directory. The first two commands regenerate the tables and download about 48 MB. Compare the resulting SHA-256 values with the saved ones. The last command alone checks the saved overlaps without a network connection.

```sh
w=$(mktemp -d)
python3 scan.py "$w"
python3 check.py
```

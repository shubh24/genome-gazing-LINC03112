# Could the act of reading the RNA change its lifetime?

**The RNA structure permits this explanation. We have no direct measurement of decay for LINC03112.** The number of copies present depends on how quickly the cell makes them and how long they last.

## Test 1. Does the stop position fit?

A cell can break down RNA after a ribosome stops reading it. One possible mechanism is nonsense-mediated decay (NMD). A stop more than 50 to 55 letters before the last RNA join can trigger this process. The rule has exceptions, especially for short reading frames. See the [mechanism review](https://pmc.ncbi.nlm.nih.gov/articles/PMC11113733/) and the [review of short reading frames](https://pmc.ncbi.nlm.nih.gov/articles/PMC7172355/).

The first exon of PB.107472.768 has 768 letters. The last letter of the stop signal is at position 586 for A and 573 for B. That leaves [182 or 195 letters](position.csv) before the join. Both pass this distance check. The calculation assumes that a ribosome starts and stops at the proposed positions. It cannot tell us if that happens. A completed peptide and RNA decay can occur together.

## Test 2. Is there a general change in the same cells?

[Earlier work](https://pubmed.ncbi.nlm.nih.gov/21596314/) connects a small regulatory RNA called miR-128 to lower activity of this system during neural development. [Other experiments](https://pubmed.ncbi.nlm.nih.gov/24529710/) link UPF1 to neural differentiation. Neither result identifies LINC03112 as a target.

We used the same [one-donor atlas](../longreads/report.md). The atlas has no values in predicted_NMD. We matched full splice chains by exact transcript ID and version to [GENCODE 47](https://www.gencodegenes.org/human/release_47.html). We found 50,871 models with protein_coding labels and 3,450 with nonsense_mediated_decay labels. A match of splice sites does not guarantee the same RNA ends. LINC03112 is outside these two classes.

For each gene we pooled samples by stage. We divided counts for the decay class by counts for both classes. We required both classes somewhere in the series and at least 20 combined counts per stage. In **1,083 of 1,568 genes** the share rose between days 0 and 30. The median share went from 2.14% to 2.87% to 3.31%. The median change within a gene was only 0.56 percentage points. See [threshold checks](summary.csv) and [gene counts](pairs.csv).

This direction fits reduced RNA removal. Changes in splicing or RNA production could give the same result. It is not a measurement of decay. The [RNA levels of decay factors](factors.csv) changed in different directions. UPF1 RNA fell at day 4 and partly recovered at day 30. RNA levels cannot establish protein activity. These results cannot explain the size of the LINC03112 change.

## Test 3. Can existing experiments test LINC03112 directly?

We searched titles and attributes in the saved human RNA screen for UPF1, UPF2, SMG1, SMG6, SMG7 and nonsense-mediated decay. This subset includes controls. The initial screen omits many runs with zero joins. Of [33 matching records](screen.csv) in ten projects, none had more than two marker reads. We did not estimate an effect. The join alone cannot identify the full version.

## Next comparison

Compare new RNA starts, total RNA and RNA lifetime for each version at the same stages. A constant start rate with longer lifetime would favor slower removal. More new starts with unchanged lifetime would favor increased production. To identify NMD specifically, find data with a measured change in this pathway, positive controls and enough reads specific to each RNA version.

## Reproduce

Follow the [methods](../../docs/REPRODUCE.md) to prepare the two atlas parquet files and neural/screen.tsv. Run here with Python and DuckDB 2.0.1. The GTF SHA-256 was df11938c66d2b39f8ebbdb5f1720919321f9cf9d58f02b019753f6a24ca3db24.

```sh
curl -fsSL https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_47/gencode.v47.annotation.gtf.gz -o v47.gtf.gz
python3 check.py ../longreads v47.gtf.gz
python3 perturb.py ../neural/screen.tsv
```

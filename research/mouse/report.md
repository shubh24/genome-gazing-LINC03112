# Mouse RNA during neural development

The [Bonev study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96107) has two samples at each stage. We searched 373,306,028 read pairs around chromosome 7 in [the C57BL/6J reference](https://www.ncbi.nlm.nih.gov/nuccore/OZ077248.1?from=489541&to=497540). The recipe is at 492541–492669. We found evidence that the RNA containing this region connects to two later sections.

| Stage | Recipe matches in the two samples | First join | Second join |
|---|---|---|---|
| Stem cells | 0, 1 | 0, 2 | 0, 2 |
| Neural precursors | 8, 19 | 1, 6 | 2, 10 |
| Neurons | 1, 7 | 0, 4 | 0, 2 |

The counts are raw pairs per sample. They do not measure the percentage of molecules. Read counts differ between samples. See [the earlier rates](../../development/mouse129.csv) for the comparison per 100 million. Each recipe match requires 30 consecutive letters. Raising the requirement to 40 letters gives 0 and 1 in stem cells, 8 and 18 in precursors, and 1 and 6 in neurons.

The first join links position 492712 to 493317 or 493313. The second links 493435 to 493619. Four pairs showed both a recipe match and the first join. These counts overlap. We found two other first join positions in single pairs. Both are after the recipe. Without the start position, we cannot tell whether these RNAs contain the recipe. We cannot use them as a count of copies that skip the recipe.

The RNA amounts in different regions give different ratios. For example, the first precursor sample has eight recipe matches but only one match in a 129-letter region near the last exon. Dividing these numbers cannot measure the percentage of RNA molecules with the recipe. We have no reliable mouse equivalent of the two human models.

## Checks

The search used an 8,000-letter region around the recipe. The first pass retained a pair if either end matched 21 consecutive letters with at least three different bases. We then checked exact joins on the expected strand with at least 12 letters on each side and GT–AG boundaries. Other joins can lie outside this region or fail these criteria. The search does not prove genome-wide uniqueness.

All six archive checksums and read counts passed. The recipe counts agreed with the earlier scan in all six samples. We checked all 29 pairs with candidate joins against the original archives. The small candidate files remain. Run python3 quantify.py and python3 depth.py in this folder to reproduce the tables. The earlier files are necessary only for a full archive check.

# Are the three proposed tail residues unusual?

20 December 2026 · [Article review](README.md) · [All 42 positions](tail.csv)

We checked the two cysteines at positions 33 and 38 and the histidine at 40. These are the three positions in [Pond’s proposal](https://spond.github.io/CV.js/blog/2026-12-18-linc03112-microprotein-conjecture-25.html). The proposal led us to the sites. This is an exploratory check of existing data. We did not repeat the selection model.

| Position in A | Other references with the same amino acid | Other references that use a different DNA triplet |
|---|---:|---:|
| Cysteine 33 | 38 of 38 | 2 of 38 |
| Cysteine 38 | 38 of 38 | 28 of 38 |
| Histidine 40 | 38 of 38 | 7 of 38 |

**All three amino acids stayed the same. So did 34 of the 39 remaining positions.** These counts support conservation of A. They cannot tell us whether the three positions form a zinc binding site or a link between the two cysteines. The DNA does not show the physical distance between the residues in a folded chain.

There is an extra reason to examine position 40. It lies beyond the ordinary B stop in humans. Our [earlier public variant table](../natural/variants.csv) records two variants that change this histidine. They leave the predicted B amino acids unchanged. Each appeared on one chromosome copy in that table. The substitutions are H40Q, [rs1468947534](https://gnomad.broadinstitute.org/variant/X-2584035-G-C?dataset=gnomad_r4), and H40Y, [rs1252631910](https://gnomad.broadinstitute.org/variant/X-2584037-G-A?dataset=gnomad_r4). We do not know their effects. Changes to RNA remain possible. The different spellings of cysteine 38 can instead change the [predicted end of B](../kozak/README.md).

## Reproduce

Run `python3 tail.py` and `python3 check.py` in this directory. Python 3.11 or later, standard library only. No downloads.

We used the first five blocks in [the GRCh38 Multiz 100 alignment](../../blocks.maf) and kept the intact UCSC entries in [the earlier table](../../comparisons.csv) as in E001 and E004. We took the reverse complement of each 129-base interval. We compared each of the first 42 triplets and its translation with hg38. We counted a reference once at each position. Multiple DNA changes in one triplet count as one changed triplet. The stop is excluded. These 38 comparisons share ancestors. Missing and incomplete sequences were already excluded. A separate check uses the earlier GRCh38 variant rows with PASS and a change in the amino acid. A blank cell does not establish that a change is absent from the population.

## Check of the stop signal

A further question concerned the DNA triplet TGA. We retrieved the three letters immediately after amino acid 42 in the same 38 nonhuman sequences. All 38 contain TGA. The initial filter requires a stop but allows any of the three standard stops. The equivalent RNA triplet UGA normally ends translation. To read it as the amino acid selenocysteine, human cells usually require a structure called a SECIS element elsewhere on the same RNA and specialized machinery. [The mechanism](https://pmc.ncbi.nlm.nih.gov/articles/PMC1084265/) cannot be inferred from the triplet alone. We did not verify such a structure or measure reading beyond A.

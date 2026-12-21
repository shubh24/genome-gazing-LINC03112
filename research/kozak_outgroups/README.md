# Start signals in 12 nonprimate mammals

Does the human pair of start signals occur outside primates? If it is specific to apes, other mammals should lack the same pair. This is an exploratory DNA comparison. See the [selection rules](PLAN.md).

## Results

All 12 species have G three bases before A and C immediately after the ATG at A. Two species also have ATG exactly 106 bases before A. The cat and recent dog references match the human pair of key bases at **both** starts. The 17 bases around B differ from human at only one position, −6. The older dog reference differs at more positions.

| Reference | A, −3 and +4 | DNA at −106 | B, −3 and +4 | First B stop through A |
| --- | --- | --- | --- | --- |
| Human control | G C | ATG | C C | +113 |
| Cat, F.catus_Fca126_mat1.0 | G C | ATG | C C | None |
| Dog, ROS_Cfam_1.0 | G C | ATG | C C | None |
| Dog, canFam3, same species | G C | ATG | T T | None |
| Mouse | G C | GGT | — | — |
| Rat | G C | CCC | — | — |
| Naked mole-rat | G C | CCT | — | — |
| Cow | G C | CAC | — | — |
| Sheep | G C | GGA | — | — |
| Horse | G C | CGG | — | — |
| Opossum, Tasmanian devil, tammar wallaby | G C | GTG | — | — |
| Platypus | G C | CGC | — | — |

The Kozak sequence is the RNA around a possible translation start. We read the corresponding DNA in the reference genome. A dash means there is no ATG at this distance. We did not give these sites a strength score. For the same reason, a nearby ATG does not count as B.

In human DNA, codon 38 of A is TGT. All 12 other species have TGC. Both encode cysteine. The last letter of this codon also begins a three-letter group in the B reading frame. Human TGA signals a stop. The other 12 species have CGA. Only cat and dog have the B ATG needed for the comparison here. In these references, the same start pattern can occur without the human stop.

## Data and procedure

- [lookups.csv](lookups.csv) lists the results of 14 [Ensembl](https://rest.ensembl.org/documentation/info/symbol_lookup) DHRSX symbol queries. Eight gave a gene record. Six gave no match, including the query with the alias alpaca. A failed query cannot show that a gene is absent.
- [windows.csv](windows.csv) lists each assembly, chromosome or scaffold, strand and interval. Coordinates start at zero and exclude the end. SHA-256 covers uppercase DNA in reference order without whitespace. For each Ensembl record we requested about 150 kb upstream and 70 kb downstream of the first DHRSX base. The goat scaffold ends at 546721. We limited that request to the available DNA.
- We reused the first block of the [E002 alignment](../evolution/region.maf). We took 6,000 bases around each selected interval's lower boundary from the [UCSC sequence API](https://genome.ucsc.edu/goldenPath/help/api.html). We also used the [E067](../animalstarts/) rat interval and [mouse DNA](../mouse/window.txt). These are new calculations on the same references.
- We searched both DNA strands for ATG with 42 amino acids and then a stop. At least 32 residues had to match the human prediction. Each retained interval had one hit on the expected strand. Hits matched 36 to 42 residues. All 14 hits had TGA at the end of A. The selection rule excludes sequences with changed starts or lengths.
- [sites.csv](sites.csv) gives the one-based position of the first base of A on its coding strand. The checksum covers 245 bases from 116 before A through the end of its stop codon. The 17-base contexts use positions −10 through −1 and +1 through +7, with ATG at +1 through +3. Key pairs show −3 and +4. For offsets along the DNA we use A as zero. We read complete triplets from −106 through the last complete triplet in this interval. The first stop position uses the same zero. We also read A codon 38 and the triplet at +113 independently.
- The human control matched the expected starts and stop. Human, mouse and rat each reproduced the E067 checksum for the 586 bases around A. The mouse and rat full intervals also matched E067.

Of 22 intervals, three UCSC requests returned HTTP 400 for orcOrc1, odoRosDiv1 and chrAsi1. Five intervals had no qualifying hit in elephant, armadillo, goat, ferret and giant panda. The other 14 gave 12 nonprimate species, a second dog reference and the human control. Differences between dog references remain unresolved. Species share ancestors and the two dogs count as one species. A fixed distance may miss a shifted start. This test cannot show that the RNA includes either site or that a ribosome uses it.

## Reproduce

Run from this folder with Python 3 and curl. Keep reference downloads outside Git. Live responses and assembly versions can change. Compare the accessions and hashes before use.

```sh
export WORK=$(mktemp -d)
python3 lookup.py
python3 retrieve.py
python3 scan.py
python3 check.py
```

Run only `python3 check.py` to check the saved tables offline.

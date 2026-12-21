# Do three cartilaginous fish have a sequence like A?

20 December 2026. We checked the three sites in [Pond’s 18 December update](https://spond.github.io/CV.js/blog/2026-12-18-linc03112-microprotein-conjecture-25.html). This is a new calculation on the same public genome records. The predicted amino acids and all three DNA difference counts agree.

**The printed intervals cover 127 bases.** They extend from the first letter of ATG through the first letter of TGA. Two more bases in reading order complete each stop. These coordinates include both ends and start at one.

| Species and reference | Full 129 bases | Strand | Changed bases | Amino acids identical to human A | Change | Triplet at −106 |
|---|---:|---|---:|---:|---|---|
| [Blonde ray](https://www.ncbi.nlm.nih.gov/nuccore/NC_137366.1) | 8,694,934–8,695,062 | + | 18 | 42 of 42 | None | TTA |
| [Elephant shark](https://www.ncbi.nlm.nih.gov/nuccore/NW_024704745.1) | 79,666,179–79,666,307 | − | 16 | 41 of 42 | I5V | GTG |
| [Greenland shark](https://www.ncbi.nlm.nih.gov/nuccore/NC_140996.1) | 217,738,692–217,738,820 | − | 18 | 41 of 42 | V8I | CCG |

All three retain cysteine at positions 33 and 38, and histidine at 40. Both changes occur before the proposed membrane segment at positions 11–29. The letters around A are G at −3 and C at +4 in all three. None has ATG at the exact human B distance. GTG differs by one letter. Other starts are possible. The DNA cannot show which starts cells use or what a finished chain does.

## Reproduce

Run in this directory with Python 3.11 or later and curl.

```sh
w=$(mktemp -d)
python3 scan.py "$w"
python3 check.py
```

[scan.py](scan.py) gets 200 bases on each side of each printed interval from NCBI. It checks both strands of each 527-base window for every ATG with 42 amino acids before the first stop. Each window gave exactly one hit. Compare all 129 bases to GRCh38 X positions 2,584,026–2,584,154 on the reverse strand using the [saved reference](../../rna-pairs/fields.py). The third-position counts include the unchanged stop. GC3 is the percentage of the 42 amino acid triplets with G or C at position three. Measure −106 from the A of ATG in reading order, as in [E067](../../experiments/E067.md).

[fish.csv](fish.csv) includes the 17-letter regions around each start, the coding comparison and the SHA-256 of each uppercase genomic window. The offline check verifies the saved counts and coordinate conventions. Fetch the sequences to repeat the search. The windows do not establish neighboring gene order or date the origin of A.

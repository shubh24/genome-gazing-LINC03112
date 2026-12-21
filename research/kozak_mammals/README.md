# Are the DNA sequences around A and B different in apes?

20 December 2026. This is an exploratory test. Read the [plan](PLAN.md), [methods](METHODS.md), [species table](species.csv) and [counts](summary.csv).

**The DNA near the starts does not separate apes from other primates.** Many monkeys have the same 17 letters as humans around both A and B. The difference near the stop for B is more informative. That stop is common in the ape sample. It also occurs in a slow loris, two flying foxes, a pig and a peccary.

## Where to look

The ribosome reads RNA in groups of three letters. ATG in DNA gives AUG in RNA, a possible start signal. The letters near AUG form its Kozak context. The first letter of ATG is +1. A or G at −3 and G at +4 can favor a start. See [Kozak, 1986](https://doi.org/10.1016/0092-8674(86)90762-2).

| Human start | 10 letters before | Start | 4 after | −3 | +4 |
|---|---|---|---|---|---|
| B | AGCATTGCGG | ATG | CGGC | C | C |
| A | CGCTGGGGCC | ATG | CAGT | G | C |

B comes 106 DNA letters before A in humans. B has neither favorable letter. A has one. This test cannot give the probability of starting at either site.

## Counts for 334 species

We compared each site with its aligned position in human DNA. The table gives counts of species. It includes one reference sequence for each species that passed the A checks.

| Group | A has only the favorable −3 | A has neither | B has only the favorable −3 | B has neither | B triplet differs from ATG | B data incomplete |
|---|---:|---:|---:|---:|---:|---:|
| Apes including humans | 19 | 1 | 0 | 20 | 0 | 0 |
| Other primates | 176 | 0 | 1 | 134 | 1 | 40 |
| Other mammals | 137 | 1 | 0 | 124 | 7 | 7 |

No complete ATG context had a favorable +4. At B, 278 of 279 complete ATG contexts had neither favorable letter. One pig-tailed macaque had G at −3. Its aligned B was 95 bases before A. Its predicted B stop preceded A. Two of the 47 incomplete B records had ATG with missing surrounding letters.

We then required both ATGs, both 17-letter windows and every letter between the starts. [252 species passed](strict.csv). Both windows matched human in 19 of 20 apes, 100 of 134 other primates and 0 of 98 other mammals. The eastern hoolock gibbon had C at −3 near A. Its spacing was 107. Within the complete records, 94 other primates matched both human windows **and** the 106-base spacing.

When we shortened the windows to −6 through +5, three fruit bats in the genus *Rousettus* matched both human sequences at spacing 106. We confirmed all intervening letters in *R. aegyptiacus* and *R. leschenaultii*. In *R. madagascariensis*, nine letters were unavailable. Other mammals also matched these shorter windows at different distances.

## Same starts, different stops

At spacing 106, B reads the overlapping letters in a different set of triplets from A. A can use TGT or TGC as codon 38. Both give cysteine. The last letter of this codon is the first letter of a B triplet. A change there can change TGA, a stop, to CGA, a signal for arginine.

| Complete B to A sequence at spacing 106 | Species | First B stop at A letter 114 | No B stop through A |
|---|---:|---:|---:|
| Apes | 17 | 17 | 0 |
| Other primates | 126 | 1 | 125 |
| Other mammals | 52 | 4 | 48 |

A letter 114 is offset +113 when the first A letter is zero. The stop would give a B chain of 73 amino acids. This prediction extends [E002](../../experiments/E002.md). The same stop outside apes rules out a strict ape-only claim. The data do not show if these animals make the same chain.

The five examples below have a complete sequence from public genome records. Each also matches every known letter in the corresponding alignment interval. The links show the DNA in genomic orientation.

- [Sunda slow loris](https://www.ncbi.nlm.nih.gov/nuccore/PVIV010017968.1?from=25074&to=25331) is the only slow loris with usable data here.
- [Chacoan peccary](https://www.ncbi.nlm.nih.gov/nuccore/PVHT021183672.1?from=5999949&to=6000206) and [pig](https://api.genome.ucsc.edu/getData/sequence?genome=susScr11;chrom=chrUn_NW_018085344v1;start=681188;end=681446) both have this predicted stop.
- [Indian flying fox](https://www.ncbi.nlm.nih.gov/nuccore/CACVBW010002133.1?from=6209&to=6466) and [Bonin flying fox](https://www.ncbi.nlm.nih.gov/nuccore/BMBI01003580.1?from=4425&to=4682) have identical 258-base intervals. These are related species.

## Limits

These counts describe the sampled assemblies. Relatives can inherit the same sequence from one ancestor. Data gaps differ by group. The test selects intact A regions, so the counts cannot estimate the frequency of A in all mammals.

The [ape assembly check](../kozak_apes/README.md) found 106 bases between the starts in newer western gorilla and siamang references. Older references in this table have 107 and 103. Use the newer sequences to discuss these species. The tables here preserve the original assembly selection rule.

DNA sequence cannot tell us which RNA version reaches a ribosome. It cannot show which AUG a ribosome uses. A missing stop through A can mean the chain continues beyond the measured region.

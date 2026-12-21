# E115 · How often does a protein start match another peptide exactly?

**About three in four comparable starts have an exact match to a different peptide.** We gave each start the same two chemical changes that would make A match actin. Of 668 distinct starts, 507 (75.9%) then had exactly the same numbers of each element as a plain peptide from another human protein. A total of 650 had at least one match within 5 parts per million (ppm).

The modified A start has **six** distinct exact matches. The median for the comparison starts was two. A total of 166 of 668 had six or more. A match to some peptide is common in this reference.

**What about that specific actin fragment?** None of the 668 starts had its formula. We chose that fragment after we saw what the study identified. This comparison cannot tell us how likely that particular observation was. Equal formulas give us no evidence that A works with actin or has the same function.

## What matches A?

The first ten letters are MQSLISPVTK. The changes add an acetyl group at the start and oxygen to methionine. [E110](../aformula/README.md) shows the calculation.

| Plain sequence with the exact modified A formula | Length | Reviewed proteins |
|---|---:|---:|
| EITALAPSTMK | 11 | 6 actins |
| PAVITLTCSEK | 11 | 1 |
| QEITAVLEMK | 10 | 1 |
| QLDMELVSVK | 10 | 1 |
| SCSISPVLEVK | 11 | 1 |
| SEPSVIIVSCK | 11 | 1 |

Six sequences in 11 proteins give the same mass. Counting the six actins as one sequence prevents duplicate counts. Another 12 sequences fall within 5 ppm. One is ELLAVPDNYK, at −2.905 ppm. These are calculated possibilities. The instrument did not necessarily detect them.

| Query | Different exact sequences | Different sequences within 5 ppm, including exact |
|---|---:|---:|
| A start without changes | 8 | 22 |
| A start with oxygen only | 4 | 21 |
| A start with acetyl only | 8 | 18 |
| A start with both changes | 6 | 18 |
| Plain EITALAPSTMK after excluding its six source proteins | 5 | 17 |
| Plain ELLAVPDNYK after excluding its source protein | 9 | 23 |

## Does the choice of comparison change the result?

| Comparison with the same two changes | Exact | Within 5 ppm |
|---|---:|---:|
| Distinct ten-letter starts | 507/668 | 650/668 |
| Count each formula once | 477/637 | 620/637 |
| One methionine and no cysteine, as in A | 421/503 | 498/503 |
| Same restriction and starts with MQ | 9/10 | 10/10 |
| Mass within 5 percent of the modified A start | 250/309 | 301/309 |
| Nine to eleven letters | 1,567/2,059 | 2,020/2,059 |

The groups overlap. Only ten starts met the narrow MQ comparison. The main sample came from 683 proteins. Counting isoleucine and leucine as interchangeable kept the same 668 starts. The [plan](PLAN.md) also included a second digestion. We allowed up to two missed cuts and added the [fixed chemical group on cysteine](https://www.unimod.org/modifications_view.php?editid1=4) from [E102](../afractions/METHODS.md) on both sides. Then 532 of 668 starts had an exact match. A had ten exact sequence matches and 85 within 5 ppm. Cysteine changes remove three original exact matches. Missed cuts or modified cysteines add others.

## Method and limits

We used the [E085 reference](../amembrane/sources.csv) of 20,414 reviewed primary human proteins in UniProt UP000005640, release 2026_04. The compressed FASTA checksum matched. We reused the [element counts and masses](../aformula/formula.py) from E110. We added six [amino acid formulas](https://www.matrixscience.com/help/aa_help.html). We tested no new spectra.

- Cut after every K or R, including before P. Include protein ends. Keep pieces of at least seven standard amino acids and at most 4,600 Da. The plain reference contained 532,136 distinct sequences from 562,502 sites. We used all eligible lengths for competitors.
- Take the first piece of each protein. Require ten letters, initial M, a different second letter, and final K or R. Keep the initial M. Assume the two changes for calculation only. Exclude all source proteins for each start and the same sequence with any I and L substitutions. For the six named queries, exclude all proteins containing that query even with I and L substitutions.
- Compare integer element counts for exact matches. Compare neutral masses within 5 ppm separately. Count each distinct start once. If a group combines several starts under one formula, count a match for that formula if any member qualifies. We added the comparison with the specific actin formula and the count with six or more matches after inspecting the main result.

The sequence library gives every possible piece equal standing. Real samples differ in abundance, digestion, chemical changes and detection. The calculation gives no probability that a measurement belongs to A.

## Reproduce

[Start records](starts.csv) · [Group counts](counts.csv) · [Reference counts](library.csv) · [Control counts](controls.csv) · [Candidate sites](candidates.csv) · [Code](twins.py) · [Offline check](check.py)

Run `python3 check.py` here without a network connection. To recalculate with Python 3.11 or later and curl, run the following here. The script verifies SHA-256 against E085 before writing tables. The live release can change. The candidate start position counts from 1. Rows with eligible equal to zero show excluded control hits.

```sh
d=$(mktemp -d)
curl -fsSL 'https://rest.uniprot.org/uniprotkb/stream?query=%28proteome%3AUP000005640%29%20AND%20%28reviewed%3Atrue%29&format=fasta&compressed=true' -o "$d/ref.gz"
python3 twins.py "$d/ref.gz"
python3 check.py
```

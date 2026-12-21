# How to reproduce the comparison

20 December 2026. Python 3.11 or later and curl. The Python code uses the standard library. Run the commands from this folder. The [plan](PLAN.md) distinguishes the original test from the later question about birds and fish.

## Inputs

The [mammal comparison](../kozak_mammals/README.md) defines the alignment sources, reference priority, coordinates, checksums and excluded rows. It extends [E002](../../experiments/E002.md). The [direct primate check](../kozak_apes/METHODS.md) and [other mammals](../kozak_outgroups/README.md) are separate checks of genome versions. We did not add them to the counts in this report.

We used the [reporter study files and hashes](../kozak_measure/METHODS.md) for the mouse model. To reproduce all source tables, first follow the methods for each linked comparison. To repeat the summaries from the saved files, use the following commands. The three small DNA requests use the coordinates in [E067](../animalstarts/sequences.csv).

```sh
set -e
w=$(mktemp -d)
curl -fsSL https://pmc-oa-opendata.s3.amazonaws.com/PMC4299517.1/msb0010-0748-SD3.txt -o "$w/msb0010-0748-SD3.txt"
curl -fsSL https://pmc-oa-opendata.s3.amazonaws.com/PMC4299517.1/msb0010-0748-SD8.xlsx -o "$w/msb0010-0748-SD8.xlsx"
python3 integrate.py "$w"
python3 birds_fish.py "$w"
python3 diagram.py
python3 check.py
```

Only the last command is required for offline verification. It rebuilds the summaries from the saved input tables. It checks the scores against the earlier shared contexts. Use the full commands to verify the original model and the three DNA checksums.

## How we counted

1. [integrate.py](integrate.py) uses the reverse strand of GRCh38 chrX. A starts at 2,584,154 and B at 2,584,260. Both are one-based coordinates. We use the [earlier genomic extraction](../../rna-pairs/fields.py) as a direction check.
2. For the start context the first A of ATG is +1. Position −1 is the base immediately before ATG. Keep the 10 bases before ATG, the start itself and four bases after it. The 11-letter model uses only six before and two after. Score the two key positions by counting A or G at −3 and G at +4. Count a match to human only if **both** sites match. Some changes preserve the score.
3. Use one row per species in [species.csv](../kozak_mammals/species.csv). Require intact A, two unambiguous 17-letter windows and an aligned B ATG that is also at the fixed distance of 106 letters before A. This gives 211 [pairs of windows](windows.csv). Require all intervening letters for [paired.csv](paired.csv). This removes 16 references. Of the 252 with continuous sequence and both aligned ATGs at any distance, 57 have another spacing. Missing and shifted sites are distinct.
4. [groups.csv](groups.csv) reports counts and nested filters. [site_groups.csv](site_groups.csv) compares complete intervals, the wider set of windows and Cactus alone. After the initial comparison we also separated Old World and New World monkeys. [clades.csv](clades.csv) uses explicit genus lists in the script. We check that each primate in the table has one group. See the [UCSC 447-way track](https://genome.ucsc.edu/cgi-bin/hgTrackUi?db=hg38&g=cons447way) and [primate phylogeny](https://pmc.ncbi.nlm.nih.gov/articles/PMC12120848/). The single-alignment check deliberately excludes supplementary windows. Shared ancestry, genome quality, missing sequence and the intact A filter prevent a simple population estimate.
5. Use the [published model estimates](lookup.csv) for each 11-letter sequence. Check which sequences appear among the 79 direct Figure 4 controls. In [second.csv](second.csv), enumerate every possible three-letter code for the predicted second amino acid with the standard nuclear genetic code. Ask if any can begin with G. This calculation assumes a peptide of the specified sequence.
6. For the B stop only, use zero for the first letter of A. Read complete triplets from −106 until the first stop or the end of A. The B stop at +113 starts at letter 114 in ordinary counting. The predicted length is (106 + 113) / 3 = 73 amino acids. A blank stop in a complete interval means no stop through A. No length was assigned. For the [example](example.csv) use [E002](../evolution/frames.csv) again, translate all of A from hg38 and chlSab2, then extract letters 112–116. The [diagram](diagram.py) uses those saved results. The references differ at other DNA positions too.
7. [birds_fish.py](birds_fish.py) retrieves 457 preceding bases plus the 129 bases of A on the positive strand. Check all three 586-letter hashes against E067. Compare each of the 42 human groups with the corresponding animal group. A different triplet that specifies the same amino acid counts as a synonymous change. Exclude the final stop. Confirm the triplet at −106 and report the A window. No mouse scores were applied to other classes of vertebrates. Both fish copies belong to the same species.

The comparison tests a specific pair of nearby sequences. It does not test the entire RNA, the frequency of either start, or the function of either predicted product.

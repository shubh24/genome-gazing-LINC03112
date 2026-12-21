# Which fragments can identify the 42 amino acids of A?

20 December 2026 · [Plan](PLAN.md) · [Methods](METHODS.md) · [Counts](catalogs.csv)

**The first fragment can help distinguish the proposed 42-amino-acid chain from a longer prediction. The last fragment can show that reading reached the end of A. Neither alone establishes the length of the whole molecule.** This is a check on how to interpret a future measurement. We did not detect a peptide.

## Why the longer prediction needs caution

[E040](../../experiments/E040.md) found a GTEx entry with 18 amino acids before A. We checked the [original coordinates](mapping.csv) for `ALL_29834935.p2` against GRCh38. The predicted protein starts at the third letter of its RNA section. Its first triplet is CCG, which specifies proline. The first ATG, the usual start instruction, occurs at A. The 60-amino-acid record is consistent with an incomplete prediction at the beginning. It gives no evidence that cells start at CCG.

We also checked the [three earlier RNA models](models.csv) that contain A. Two have a stop in the A reading frame 60 DNA letters before A. The third begins 33 letters before A. In all three, there is no ATG in that reading frame between the preceding stop or RNA beginning and A. No triplet in that interval differs from ATG by just one letter. The earlier B start uses a different grouping of three letters.

## What a protein search could find

Trypsin is an enzyme that cuts proteins into fragments. These are [predicted fragments](boundaries.csv) if it cuts at all the usual sites.

| Fragment | From A | From the 60-amino-acid prediction | What a reliable measurement could tell us |
|---|---|---|---|
| `MQSLISPVTK` | Yes | No | Supports the predicted beginning of A. Other processing could produce this beginning. |
| `APRPPARPAGAMQSLISPVTK` | No | Yes | Would show a chain extending before A. It would not establish its exact beginning. |
| `AILVALFIFAILLILYVILWYICR` | Yes | Yes | Identifies the middle. It cannot establish either end. |
| `DVDCDHGI` | Yes | Yes | Includes the last seven positions beyond position 35. It cannot identify which start was used. |

A strong test would identify the intact molecule and both ends. Even the correct intact sequence would leave open whether the cell produced it directly or by cutting a longer chain. A separate observation is needed to establish a function.

## Where else could those fragments come from?

- We searched all 455 sequences in the [human reference genome](genome.csv). Each A fragment occurred at the corresponding region on X and Y only. Those two copies cannot be distinguished from the sequence alone. Allowing an exchange of isoleucine and leucine did not add any sites for A.
- None occurred in 42,545 reviewed human protein records. Among 2,753,535 GTEx predictions, the same single longer entry contained all three fragments as strings. Its predicted cut sites do not give the separate ten-letter first fragment. A search restricted to those entries can miss that fragment.
- We also checked the [authors’ less restrictive list](https://github.com/ATPs/human_novo_protein_2022) of 389,057 predictions with some peptide evidence. No entry contained any of the three sequences. This extends the earlier analysis of the same study. It does not test the raw measurements again.

The DNA search cannot cover all possible joins between RNA sections, variants or processing. Sequence matches also cannot rule out other explanations for a noisy measurement. The [controls](METHODS.md) test the search code. They do not show whether an instrument could detect A.

# E126 · Do rat ribosomes give a stronger signal at D–A than at D–V?

21 December 2026 UTC · [Plan](PLAN.md) · [Methods](METHODS.md) · [Inputs](sources.csv) · [Offline check](check.py)

**No general increase appeared in this rat hippocampus sample.** At other coding genes, the signal for D–A was 0.79 times the signal for D–V. The 95% interval from resampling genes was 0.70–0.89. The more specific test of the three codons in the proposed peptide had too little signal.

D means aspartate, A means alanine and V means valine in these pairs. The separate name *peptide A* refers to the predicted 42 amino acids. We tested a possible explanation for the signal near its position 35. A ribosome holds the growing chain at the P site. It receives the next amino acid at the A site. We asked if more reads occur with D in the P site when the next amino acid is alanine.

We reused the one [adult rat hippocampus sample SRR9596299](https://www.ebi.ac.uk/ena/browser/view/SRR9596299) from [E122](../arattarget/README.md). A read is a short sequence from an RNA fragment. Its ends help estimate where a ribosome was. Counts of reads cannot tell how long an individual ribosome stayed there.

## Main comparison

We selected 17,746 known coding genes before examining their reads. Within a gene, we paired opportunities for D–A and D–V with the same three DNA letters for D. The analysis included 6,664 genes with both pairs. Of these, 1,803 had at least one read at a paired position in the expected reading frame.

| Result from the matched positions | D–A | D–V |
|---|---:|---:|
| Possible positions | 16,738 | 17,478 |
| Reads in the expected frame | 3,196 | 4,058 |
| Reads after counting each proposed label once per site and length | 2,336 | 2,965 |

The ratio accounts for how many sites each gene contributes. A ratio above 1 would support the proposed direction. A lower signal cannot establish faster translation. RNA sequence, the way researchers cut the fragments and the way the instrument recovers them can change the counts.

| Comparison | D–A divided by D–V | 95% interval across genes |
|---|---:|---:|
| Same gene and D codon | 0.79 | 0.70–0.89 |
| Count proposed labels once | 0.79 | 0.70–0.88 |
| At most one read per position and length | 0.83 | 0.77–0.89 |
| Only 30-letter fragments | 0.79 | 0.69–0.91 |
| Only 31-letter fragments | 0.79 | 0.68–0.91 |
| Adjust for ten nearby positions | 0.78 | 0.70–0.86 |
| P site one codon earlier | 1.03 | 0.88–1.21 |
| P site one codon later | 0.97 | 0.85–1.11 |
| Match both neighboring amino acids | 0.94 | 0.45–2.01 |
| D–A–D compared with D–V–D | 0.92 | 0.33–2.74 |

The intervals describe variability across genes in this one file. They do not show how much animals differ. The D–A–D comparison had just 22 genes with a centered read. Several other amino acids in the P site also gave lower ratios when alanine came next. The effect is not unique to D.

[All estimates](effects.csv) · [Paired counts](paired.csv) · [Other P-site amino acids](other_P.csv) · [Possible sites](eligible.csv)

## The actual three-codon sequences

The [rat and human predictions](../arattarget/codons.csv) and [mouse reference](../mouse/report.md) differ at two positions. GAC and GAT both specify D. The mouse comparison holds the two D codons fixed. The human comparison also changes the first D codon. All measurements below come from **other rat genes**. None comes from a mouse or a human.

| DNA spellings at 35–37 | Predicted sequence | Eligible positions in rat genes | Centered reads | Positions with nearby reads |
|---|---|---:|---:|---:|
| Rat GAC GCG GAC | D–A–D | 39 | 0 | 9 |
| Mouse GAC GTG GAC | D–V–D | 159 | 6 | 43 |
| Human GAT GTG GAC | D–V–D | 372 | 78 | 118 |

Only two genes contained both the rat and mouse spellings. Only one contained both the rat and human spellings. There were no centered reads in either paired comparison. The zero at the rat spelling therefore gives little information.

When we compare only the first two codons, GAC GCG versus GAC GTG, the ratio is 0.77 (0.23–2.13). For GAC GCG versus GAT GTG, it is 0.13 (0.05–0.31). These tests involve different genes. The second also changes the spelling of D. It cannot isolate the effect of alanine.

[Counts before matching](contexts.csv) · [Same next triplet with two D spellings](same_next.csv) · [D–A sites](sites_DA.csv) · [D–V sites](sites_DV.csv)

## How well can we locate each ribosome?

The [start controls](../arattarget/calibration.csv) placed the P site 12 letters after the trimmed beginning in the two selected lengths. Across the interiors of known coding sequences, 53.7% of the mapped reads followed the expected grouping of three letters. This is the largest of the three groups. It leaves considerable uncertainty about individual sites.

The result weakens a general claim that D followed by alanine causes an excess of ribosome reads in this sample. It cannot establish or exclude a pause in LINC03112. A local interaction could depend on other amino acids, the RNA or other factors.

[Reference selection](selection.csv) · [Mapped reads](mapping.csv) · [Frame controls](calibration.csv)

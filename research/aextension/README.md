# E104. Does a ribosome continue past the end of A?

20 December 2026. [Plan](PLAN.md) · [Methods and commands](METHODS.md) · [Prior stop check](../pondaudit/TAIL.md)

**A longer product is possible. We found no clear evidence that cells make it.** The usual reading gives 42 amino acids. If a ribosome inserts one amino acid at the first stop and continues in the same frame, it could make 133 amino acids. The extra 91 include the amino acid at the stop. This calculation assumes that reading starts at A.

## What the RNA contains

Each of the [three human RNA models](models.csv) keeps the stop. The DNA letters TGA become UGA in RNA. The RNA continues for 182 more letters before the first splice junction. This is where the cell joins two RNA sections. This junction does not remove UGA.

| Offset in RNA | Signal | Meaning |
|---|---|---|
| 0 | AUG | Possible start of A |
| +126 | UGA | Usual stop after 42 amino acids |
| +182 | AUG | Possible separate start in another frame |
| +311 | Second section begins | A triplet crosses the junction |
| +324 and +357 | AUG | Possible separate starts in the A frame |
| +399 | UAA | Next stop in the A frame |

A frame is a way to group letters in threes. The [other starts](starts.csv) could give separate products. A fragment far downstream would not show where a ribosome started. The X and Y models share sequence. Three RNA models do not represent three independent people.

## Did ribosomes go past UGA?

We checked the 17 complete A triplets between UGA and the next AUG. We estimated the ribosome position in each protected RNA fragment. The table uses the three solvent samples from the same human neuron study, GSE180240.

| Method | Reads in frame A by sample | Total in A | Other frame 1 | Other frame 2 |
|---|---|---:|---:|---:|
| Main, 27 to 30 bases | 0, 0, 1 | 1 | 0 | 0 |
| Wider, 24 to 35 bases | 0, 0, 1 | 1 | 3 | 2 |
| First 24 matching bases | 1, 0, 3 | 4 | 5 | 6 |

Only the last method meets the planned minimum of two solvent samples with different fragment beginnings. It also places more reads in each other frame. The main signal at +150 comes from the same fragment beginning in all three methods. The methods reuse reads. The counts cannot establish continued reading of A. Moving the estimates by one triplet in either direction did not change which samples had a signal.

The wider test also found two treated reads at +156. Both had the same beginning in one sample. The drug changes ribosome movement. The search stopped at the end of the first RNA section. It could not test the predicted final stop. See [positions](sites.csv) and [counts](frames.csv).

A second study, GSE100007, retained only a small part of this region. Three precursor reads failed the frame control. Three neuron reads lacked the required tag. See [limited coverage](limited_frames.csv).

## Could UGA encode selenocysteine?

Selenocysteine is an amino acid. Its insertion usually requires an RNA structure called a [SECIS element](https://pmc.ncbi.nlm.nih.gov/articles/PMC1084265/). We searched the sequence after UGA with five [Rfam models](https://rfam.org/family/RF00031). The best score was 7.3 bits in all three models of the RNA. The lowest acceptance threshold was 35 bits.

The search detected a signal in only 12 of 24 eligible human control genes. One other control gene lacked an eligible transcript. We found no recognizable SECIS signal. The missed controls limit this result. Other forms of stop readthrough can insert a different amino acid. This test cannot exclude them. See [controls](secis.csv) and [scores](scores.csv).

## Does the possible extension persist in other primates?

We compared DNA up to the human splice boundary in 170 nonhuman primate species. We used only species with an intact A in the earlier comparison. Eleven have another stop before that boundary. Of the 159 with no such stop, 92 also preserve the human frame at the boundary. The other 67 have a length change that shifts the frame there.

The median number of amino acid matches to humans was 42 of 42 in A. It was 37 of 42 in the first 42 predicted positions after UGA. Among the 91 species with exactly 182 bases after UGA, the medians were 42 and 39. These related species share ancestry. The comparison does not test selection. Actual splice sites in these animals can differ. We could not verify a common 133-amino-acid product. See [comparisons](comparison.csv) and [exclusions](exclusions.csv).

**What would change the conclusion?** A peptide fragment with the end of A and the sequence across UGA in one chain would be direct evidence of readthrough. Its mass and sequence could help identify the inserted amino acid. A fragment taken only from the later section would leave the separate starts unresolved.

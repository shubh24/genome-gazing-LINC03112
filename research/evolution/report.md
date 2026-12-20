# Does evolution preserve two recipes?

## Result

The aligned start of B occurs outside primates. The position of its stop signal varies even when A gives the same peptide. This weakens the proposal that all these animals make the same 73-amino-acid B peptide. It leaves a possible role for the process of reading B. It does not establish this role.

## What changes

The human reference has one ATG in the 129 letters before A. It starts 106 letters before A. If a ribosome starts there, it reads frame +2 relative to A. The first stop starts at letter 114 of A. This predicts a B peptide of 73 amino acids.

- Human, chimpanzee, orangutan and gibbon have this start and stop. All four are apes. They can inherit the same change from one ancestor.
- Green monkey, sooty mangabey and capuchin have the same start spacing. They have no stop in that frame through the end of A. The sequence could continue beyond our window.
- Dog, walrus and Arctic ground squirrel also have that start spacing and no stop in the window. This rules out a simple primate-only distribution for the aligned DNA start. We do not know whether the RNA includes that start in these animals.
- In the pig-tailed macaque assembly, the aligned start is 95 letters before A. Its first stop precedes A. Check other assemblies before drawing a species conclusion. This is a different species from rhesus macaque.

## A direct comparison

Human and green monkey have the same predicted A peptide. Codon 38 is TGT in human and TGC in green monkey. Both specify cysteine. The last letter of that codon also starts a triplet in B. In human, that triplet is TGA, a stop. In green monkey, it is CGA, which specifies arginine. The crab-eating macaque assembly also has CGA. This comparison does not depend on the upstream alignment.

Across 39 continuous UCSC alignments with intact A, including human, 31 predict the human A peptide. The overlapping triplet is TGA in 11 assemblies and CGA in 28. These counts do not show that all 39 animals have a B start. The triplet also occurs as TGA in some fish. The counts cannot date the origin of B.

The gibbon has a silent difference in A that changes the predicted B peptide. The green monkey has two such differences before the human B stop. The number of separate primate branches is too small for an independent test of selection on B. The best next comparison would use more primate assemblies, matched RNA starts and ribosome measurements near the human B stop and beyond it.

## Method and limits

Run `python3 audit.py` from this directory. The script reads the local human reference and Ensembl extended alignment two directories above. It reads the [UCSC hg38 100-way alignment](https://hgdownload.soe.ucsc.edu/gbdb/hg38/multiz100way/maf/chrX.maf) from region.maf, bytes 232166064–232466063 inclusive. The [Anthropic report](https://conjectures.claude.com/genome-gazing/25) describes the upstream start as inferred. The coordinates here come from the sequence.

frames.csv includes only records with intact A and a scorable aligned upstream triplet. It retains insertions and deletions when calculating the distance. A blank stop means that the search did not find a complete stop in the measured span. Human appears in both sources. Missing, incomplete and ambiguous records cannot establish absence. The data do not verify transcription, translation or peptide function.

A_control.csv uses the shorter A region alone. It excludes gaps relative to human. The final two columns count individual third-letter differences at positions with otherwise identical local codons in both frames before the human B stop. These are comparisons with human. Related species share differences. The counts are descriptive and do not correct for the genetic code or the family tree.

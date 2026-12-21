# Can we find a close relative of A in lamprey or hagfish?

20 December 2026. Exploratory. We know the three jawed fish results from [E099](../../experiments/E099.md) and human DNA matches from [E083](../../experiments/E083.md). Pond's 18 December update reported three cartilaginous fish. Those fish have jaws. Here we ask a different question in two jawless fish.

- Compare the predicted human A residues with uninterrupted groups of 42 amino acids on both strands, in all three frames. Count all 42 positions without gaps. Use 32 or more identities as the earlier [E067](../animalstarts/METHODS.md) screening threshold. Report the highest score even if no sequence passes. Separate the requirement for an ATG start and an immediate stop from a match to the 42 amino acids alone.
- Check the local region around annotated DHRSX when possible. Verify that the reference contains the nearby marker before interpreting the result. Do not infer a gene loss from a missing label. If no gene is named, look for related sequence using a separate marker check.
- Run the same whole-genome algorithm on GRCh38 to check the known X and Y sites and look for additional human matches. Use the three E099 fish sequences on both strands as positive controls. A low score cannot establish absence of an older gene, particularly if it has changed length or uses multiple exons.

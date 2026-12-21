# Which observations could distinguish the 42 amino acids of A?

20 December 2026. This is an exploratory specificity check. We already knew [E040](../../experiments/E040.md) reported a 60-residue GTEx prediction that ends with A. Its first letter is P in the saved prediction. A prediction may cover part of a protein. We also knew [E041](../../experiments/E041.md) found short nonunique matches in other catalogs. We do not use measured spectra for this test.

1. Translate the reference region of the long human RNA model. Ask whether the 18 residues before A in the GTEx prediction match that region. Look for an in-frame ATG or stop before A. A different start or different splice form is possible.
2. Compare each complete trypsin fragment of A, both possible end fragments that include one missed cut, the full A sequence and the diagnostic upstream fragment of the longer prediction. Count exact matches and matches that allow interchange of I and L. Distinguish matches anywhere from matches after trypsin cuts. A shared sequence cannot establish which prediction supplied it.
3. Search the GTEx and reviewed human catalogs used in E040. Extend to all three groupings on both strands of GRCh38. Include alternate sequences. Keep the X and Y copies together in the interpretation. Use known catalog and genome sequences as positive controls.
4. Report methods, counts, exclusions and implications for a future peptide search. Lack of an alternative in these sources does not prove that a sequence is unique in every human sample.

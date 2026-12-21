# E112. Can a second piece hide in a mixed measurement?

20 December 2026. We knew the [E102](../afractions/README.md) mass matches and selected fragment results before this plan. We have not scored the 299 spectra for mixtures. We will use the same public brain spectra as [the actin test](../aactin/PLAN.md). This is a second calculation on those data.

## Prediction

If an instrument measured the start of A and another peptide together, the fragments of A could remain visible. This could occur even if the other peptide wins a search. Test only the first ten amino acids of A with an acetyl group at the start and oxygen added to methionine. The same initial mass fits two other pieces. They are EITALAPSTMK from actin and ELLAVPDNYK.

1. Use the 299 selected records in PXD027456. Count file, charge and initial mass checks as in the actin test. Show all readable records separately from those with matching charge and initial mass. Count overlap with E102.
2. Keep the 100 strongest positive peaks of each spectrum. Test the two types of fragments that extend from either end of A, called b and y. Allow 20 parts per million mass error. Use singly charged fragments even for a singly charged precursor. Repeat with all fragment charges up to the initial charge. Also check all positive peaks.
3. For every spectrum, remove evidence that could belong to either competing peptide. Mask b, y, a and precursor ions across charge states. Include losses of water or ammonia and isotope peaks. Count each remaining A cut position once. Record the strongest matching peak as a fraction of the strongest peak in the original spectrum.
4. The main result uses the 100 strongest peaks and singly charged fragments in spectra with matching precursor information. Flag at least three distinct cuts, both b and y evidence and one peak at least 1% as high as the strongest peak. This is a screen for a possible mixture. It cannot identify a peptide. Check how often the best result appears by chance across all spectra. Rank first by distinct cuts, then by matched intensity fraction. Compare with 499 sequences that retain both end residues, the chemical changes and the amino acid counts. Check repeated cut sites and excess matches across spectra.
5. As controls, repeat the search for each competing peptide while masking the other two. Test artificial mixtures by adding a known set of A fragment peaks to the original spectra at different strengths. Report results in the absence of added peaks. An injected signal tests only the scoring code. It cannot measure the chance of detecting A in a cell.

## Added before reading these spectra

The formula check in E110 flags three overlaps for the start of A. They include y1, b9 and b6. The mass mask must exclude these ions at the applicable charges. We will separately check for loss of CH3SOH from b ions of the modified A start and from its full precursor. See [methionine sulfoxide fragmentation](https://pubmed.ncbi.nlm.nih.gov/15359728/) and [sequence ion examples](https://pmc.ncbi.nlm.nih.gov/articles/PMC2820399/). This is an exploratory secondary check. The precursor loss alone gives no sequence information. A supporting pattern should contain at least two separate b ions with this loss. Compare their count with shuffled sequences. Keep the primary test unchanged.

For the artificial check, use four b and four y peaks with fixed small mass shifts. Add them at maximum heights of 0.5%, 1%, 2%, 5%, 10% and 20% of the original strongest peak. Use the same spectra for each level and count mixtures that pass the primary screen.

## Positive controls with real fragment patterns

Before the measurements were available, we also chose to mix spectra from two known assignments. Use all pairs of matching charge 2 records assigned to actin and ELLAVPDNYK. Scale each list by its strongest peak. Add the second at 2%, 10% and 50% of the first. Test both choices of the main sequence. This is a computer check with measured fragments. The pairs reuse the same files many times.

## Extra specificity check after E115

Before calculating observed A scores, we learned that E115 had found additional sequences that could fit the same starting mass. As a secondary check, test how many of our A fragment masses still distinguish A when we include those sequences. Use the ten exact formula matches plus ELLAVPDNYK. Then use all 85 sequences that fit within five parts per million in the study settings. Keep the planned test unchanged. The wider mask need not represent a realistic mixture of all these proteins.

## Time and fragment follow-up

[E114](../aretention/PLAN.md) selected six records that were separate from the two known time groups. We will show the same fragment results for these six measurements. They are a subset of the main data. After checking the first 44 spectra, we had seen three strict b8 losses of CH3SOH within three parts per million of the predicted mass. The extended mass list shows that a y ion from VDPGFEGVTLK has precisely this mass. Check whether these cases also have other direct A ions or direct ions consistent with this alternative. This is a follow-up to a pattern we saw. It cannot identify a peptide.

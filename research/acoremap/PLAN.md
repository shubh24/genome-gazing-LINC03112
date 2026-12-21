# E117. Which positions stay the same? Is there a conserved side of a possible helix?

20 December 2026. This is a plan for a new calculation on existing data. We know the [38-species results](../pondaudit/TAIL.md), the [shark and ray results](../pondfish/README.md) and [three matches in jawless fish](../adeep/README.md). The last group suggested positions 19–37. We have not counted the changes by site in the larger mammal panel.

## Test set

- Start with [E073](../kozak_mammals/METHODS.md). Keep the same species and assembly choices for intact A. Recover each complete sequence from the public alignments and verify the stored SHA-256 for each 129-base region. Report gaps, exclusions and differences between sources. Do not infer gene loss from a gap.
- For the main comparison, remove human and all species used to nominate the interval in E098, E099 and E105. Compare with all retained nonhuman mammals, nonprimates, separate alignment panels, one count per distinct DNA sequence and genus-balanced counts. Check variation among duplicates. Keep a separate comparison for the earlier nonmammals. Do not mix the two lamprey copies or the two zebrafish copies as independent species. Each genome can share ancestry with others. Assignments follow the source alignments. We cannot verify the history of each copy from a short interval alone.
- For each position compare the predicted amino acid and triplet with the human sequence. Count distinct changes, species and genera. Report occurrences even when a change is rare. A change in an assembly does not establish tolerance in a living organism. Look for changed DNA that keeps the amino acid. Exclude position 1 from comparisons of regions because selection of an intact ATG fixes it.

## Positions 19–37

Give equal weight to each genus and equal weight to species within each genus. Compare the mean mismatch fraction in positions 19–37 with positions 2–18 and 38–42. Compare all 23 windows of length 19 from positions 2–42 and report ties. Shuffle the 41 site values with a fixed random seed for at least 20,000 trials. Compare the target mean with a random window and with the lowest mean in each shuffled sequence. This last check takes account of the search over windows. The shuffle assumes exchangeable sites. Adjacent sites can share function. These are descriptive checks against a simple null. A species count is not a count of independent evolutionary changes.

## Predicted helix

Use [E004](../location/README.md) positions 11–29 as the main possible helix. Use positions 19–29 for the overlap and 11–33 as a sensitivity check. Do not extend the helix through 37. Use the ideal helix approximation of 100 degrees per amino acid. Measure the magnitude of the sum of the mean-centered conservation values around the helix. This allows any side. Compare with the same values in random orders within the same window. Check a uniform pattern and an artificial pattern with high conservation on one side. Check wider and narrower angles and balance of lineages. Treat fewer than four varying positions or fewer than four genera with a change in a window as insufficient evidence for a face. No test here measures a folded structure, membrane insertion, binding or peptide production.

### Additional ancestry check before counting the site changes

The Cactus records that pass E073 are all primates. The Multiz 470 panel includes many nonprimates. Use each panel's UCSC species tree separately. Keep one assembly per species per tree. Count the minimum amino acid changes at each site on the tree. This checks whether one shared difference can explain repeated mismatches. Include the human reference as a leaf if available. Exclude E098 nonhuman species for the main tree check. Repeat with them retained. Do not add counts across overlapping panels. Check the effect of dropping each broad group in the main set and using equal weight per broad group.

### Snowshoe hare check after the panel comparison

The 2019 snowshoe hare supplied all three changed amino acids in 19–37 in the main set. E073 verified that interval in NCBI record PVJM010122560.1, with start at base 2,527. Check the newer [principal chromosome assembly GCA_055471105.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_055471105.1/) from another biological sample. Check 129-letter windows on both strands for matches to the 2019 hare sequence and the human sequence. Use nonoverlapping 15-base exact seeds at offsets 0, 15, 30, 45, 60, 75, 90 and 105. A gap-free sequence with up to seven changed DNA letters from either reference has at least one exact seed. Allow wider differences in the follow-up comparison. Check bases on both sides against the 2019 scaffold. Report competing locations and differences. Keep both records separate. This check is exploratory and cannot establish a population frequency. Preserve original counts regardless of this result.

### Protein-level check after the DNA matches

The 2026 reference has an exact hare DNA hit on Y and one on an unplaced scaffold. A different copy could encode A with different DNA. Apply the E105 threshold to all uninterrupted 42-amino-acid windows in all six reading frames. Include windows regardless of start. Identify sites with 32 or more matches to human A. Report known starts and stops separately. Count the best window per scaffold. A missed region, a large change, a gap or a splice junction can still hide a copy.

### Additional comparison with earlier references

The aligned panel drops mouse and rat. After the main results, add the [E067](../animalstarts/README.md) direct references in a separate sensitivity comparison. Keep the main sample fixed. List the differences between all the E067, E074, E075, E098, E099 and E105 predictions and the panel where possible. Keep the different copies and assembly versions separate. Do not pool these records with the main test.

### Secondary check after viewing the helix diagram

The five positions with differences appeared to be on one side. The main test weights position 12 more because many genera differ there. As an additional check, ignore frequency. Measure the narrowest sector covering the five positions on the 100° projection. Compare to every selection of five of the 19 sites. Also count the selections that fit in any half-circle. This is a description of the plotted positions. It is separate from the planned weighted test.

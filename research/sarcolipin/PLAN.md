# Decision rule for the sarcolipin test

We set this rule before the dynamics results were available on 20 December 2026. These thresholds are choices for this pilot. They do not represent a statistical significance test.

## Question

Can this short simulation recover the contacts of sarcolipin with its calcium pump from several initial angles? The reference is [4H1W](https://www.rcsb.org/structure/4H1W). Use the rabbit pump SERCA1a and the rabbit sequence in that structure. A result on this pump cannot establish an interaction with human SERCA2b.

## Design

- Use the membrane region of the pump and sarcolipin positions 7–27. Make one shuffled segment with the same 21 amino acids using seed 104. Use both sequences at 0°, 90°, 180° and 270°. Use the same displacement from the site for every start. The known position guides placement. This tests local recovery only.
- Use the 100 picosecond preparation and 1 nanosecond measurement from the [previous model](../sercamodel/README.md). Include all eight runs. Check completion and simulation quality. If a comparison is unusable, report it. Do not count a failed run as evidence against binding.
- Select every pair of alpha carbons within 0.80 nanometres in the reference, one in pump chain A and one in chain B positions 8–26. In each frame count the fraction of these same 28 pairs with backbone particles at most 0.80 nanometres apart. For a shuffle use the corresponding sequence positions. Do not select contacts from the simulated positions.
- Average these fractions from 500 to 1,000 picoseconds inclusive. Compare each original segment with its shuffle at the same starting angle. Frames within a simulation are repeated observations.

## Decision

A start passes if the original segment recovers at least 50% of reference pairs on average and exceeds its shuffled control by at least 10 percentage points. Use unrounded values. Require both conditions at the same three or more angles out of four. At least two must be nonzero. Proceed to a new LINC03112 test only if the benchmark passes and the simulations are valid.

The pose, contacts during preparation and other time windows are additional checks. They cannot replace the primary result. A failed test limits the method. It cannot disprove the known interaction or exclude a different peptide.

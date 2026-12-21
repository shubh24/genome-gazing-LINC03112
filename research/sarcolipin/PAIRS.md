# Can the simulation recover the measured contacts?

## Reference

[4H1W](https://www.rcsb.org/structure/4H1W) is a rabbit calcium pump with sarcolipin. It has a resolution of 3.10 angstroms. We used the published coordinates of the alpha carbon of each amino acid. The reference includes every pair of positions from chain A and chain B positions 8 to 26 with separation at most 0.80 nanometres. We chose the threshold and the test criteria before the simulations. The [28 pairs](native_pairs.csv) involve 18 positions on the pump and 11 on the peptide.

We tested the rabbit sequence ELCLNFTVVLITVILIWLLVR at positions 7 to 27. The score omits the two end positions. We used the same positions in the shuffled control, regardless of which amino acid occupied each position. This measures recovery of the spatial arrangement. The score does not measure binding strength or identify specific chemical bonds. The pump in this test differs from [human SERCA2b](https://www.rcsb.org/structure/6LLE), which we used in the earlier LINC03112 model.

## Main test

In the simulation, a particle called BB represents the backbone of each amino acid. We used the shortest distance between the two BB particles across the periodic box for each reference pair. Each pair at most 0.80 nanometres apart counts once per frame. The [score](pair_summary.csv) is the number of recovered pairs over the last 51 frames divided by 1,428. These frames cover 500 to 1,000 picoseconds in steps of 10. A pair that persists over many frames contributes repeatedly. Neither the pairs nor these frames are independent replicates.

We required at least 50% recovery and at least 10 percentage points above the control at the same angle. At least three of four angles had to pass, including two or more nonzero angles. The [angle results](pair_gate.csv) use unrounded counts. The [counts per pair](pair_occupancy.csv) and [counts per frame](pair_frames.csv) give two ways to check the same totals.

## Additional checks

We fitted the 18 pump backbone particles to the corresponding reference alpha carbons by rotation and translation. We then measured the root mean square deviation of the 19 peptide backbone positions from their reference locations. This is one measure of the distance from the measured pose. The fit did not use the peptide. The tables also give the distance between peptide centres and two angle errors. The helix axis joins the centres of the first four and last four scored positions. The axis error is the tilt relative to the reference. The turn error is the absolute rotation about the axis after correcting the tilt. All angles are in degrees. Window averages are means of individual frame measurements.

The [placement check](pair_placement.csv) recovered all 28 pairs from the membrane orientation file. The displaced starts have zero pairs. We also reversed the initial translation on paper. This restores 17 of 28 contacts at 0° for sarcolipin and 16 for the control. This calculation ignores overlaps between particles. It tests the geometry of the score. It does not simulate a bound state.

We added a [lipid check](lipids.csv) after seeing the 0° result. At four stages we aligned the experimental pump with the simulated pump using the same 18 positions. We applied the transformation to the experimental peptide. We counted how many of its 19 projected alpha carbons lay within 0.30, 0.40 and 0.50 nanometres of a POPC lipid particle. The positions describe where the peptide would be in the measured pose. They do not describe the actual simulated peptide. A nearby lipid could interfere with recovery, or it could occupy space after the peptide moved away. These snapshots cannot distinguish the two explanations.

Only the main test determines whether the model passed. The method depends on the choice of distance threshold. A BB particle is an approximation to an alpha carbon. The native geometry and starting positions both use 4H1W. This test cannot establish independent prediction of a binding site.

## Repeat the analysis

Start in this directory. Use the Python environment from the simulations with NumPy, Biopython and MDTraj. Set the shell variable models to the location of the eight run directories and the reference files. The first three commands replace the result tables in the current directory. They read the simulation files without changing them. The last command can also run separately with Python 3.11 or later and no extra packages.

```sh
python3 reference.py "$models"
python3 placement_check.py "$models"
python3 lipids.py "$models"
python3 check_pairs.py
```

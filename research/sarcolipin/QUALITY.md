# Independent checks of the sarcolipin model

Run `python3 quality.py "$archive"` from a separate output directory. Use the run folder or a copy for the archive. The check uses Python 3.13.5, Biopython 1.89, NumPy 2.5.5, SciPy 1.18.1 and MDTraj 1.11.2. No dynamics software is necessary. To check the starting boxes alone, add `--boxes`. Keep assertions active.

## Preparation

The check reads the original protein structure 4H1W and the particle coordinates in each GROMACS starting box. It verifies the pump and peptide sequences, the 21-residue segment length, the composition of the shuffle and the two terminal residues. It checks the topology files for restraints on the pump backbone, no peptide position restraints and charge balance. The lipid and water counts can differ because the segment can displace different molecules at each angle.

The script fits the pump backbone to the experimental chain A alpha carbons with a rigid rotation and translation. It uses all 329 retained residues. It then compares the segment backbone with chain B residues 7–27. The centre is the unweighted mean of the 21 positions. An offset measures the distance from this centre to the experimental centre after pump alignment. Drift measures the distance from the starting centre after pump alignment. All distances are in nanometres. RMS denotes the square root of the mean squared displacement.

The twist is the rotation about the experimental helix axis. The axis runs from the centre of the first four backbone positions to the centre of the last four. The script obtains the best rotation from the experimental segment to the simulated one. It projects the vector part of the corresponding unit quaternion onto the experimental axis. Twice the angle from the scalar component to this projection gives the signed twist from −180° to 180°. Thus 270° is equivalent to −90°. Tilt measures the angle between the two helix axes. The final twist uses a circular mean. Its consistency is the length of the mean unit vector, from zero for cancellation to one for a common angle.

The extra geometry check in placements.csv puts the initial segment at the experimental centre by translation alone. It counts the recovered pairs at that angle. It ignores overlap. It does not measure binding or set a limit on recovery.

## Independent contact check

The script defines all 28 experimental pairs using chain B positions 8–26 and the entire chain A. It uses an alpha carbon separation of 0.80 nm or less. It verifies that all these pairs occur in the retained pump sections. The model uses the corresponding coarse backbone particles. We match positions by index for both sequences. The simulation records a particle that represents a group of atoms. Its location can differ from that of an individual alpha carbon.

For each run, quality_frames.csv has one row for the box, one after minimization, 41 during preparation and 101 during production. Preparation and production each have their own time origin in picoseconds. The program checks minimum-image distances against the aligned coordinates. It checks the trajectory lengths, steps, convergence and logs. It reports minimization warnings separately. The final averages in quality_runs.csv include all 51 recorded production frames from 500 to 1,000 picoseconds. These frames describe one run. They are not independent experiments. All checks of angles and drift are descriptive. They do not change the contact criterion.

Run `python3 quality_check.py` alongside the three CSV files to verify the saved tables without GROMACS or third-party Python packages. The field closest_environment_nm gives the nearest distance from the peptide to lipids, salt or water before minimization. A short distance at this stage can indicate an initial overlap. The field min_separation_nm refers only to the initial distance between pump and peptide.

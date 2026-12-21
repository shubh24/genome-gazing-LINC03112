# Test of the starting configuration

This additional test asks if the model can maintain the experimental contact pattern when the peptide starts in its observed position. The test is separate from the eight displaced starts.

We used the same 4H1W pump model. The file opm4h1w.pdb supplies all recorded atoms from chain B residues 7–27. The program maps this section directly into Martini particles. It does not rotate, translate or idealize the helix. The minimum pump to peptide particle distance was 0.366 nanometres. The root mean square distance between the mapped backbone and the original alpha carbons was 0.087 nanometres. The two measures refer to the starting box before minimization.

We kept the same rules for converting the peptide. The starting coordinates affect some of the side chain torsion parameters that martinize2 generates. The resulting parameters differ from those for the ideal helix. INSANE used seed 4925 to generate a new membrane and solvent. The new box had 185 POPC molecules, 3,150 water particles, 40 sodium ions and 30 chloride ions. All dynamics settings were the same as for the eight runs. More than one condition changed. Retention alone cannot validate the ability of the method to recover the interaction after displacement.

## Repeat the test

Use the same software as for the eight runs. Set model to the absolute directory with the scripts and parameters. Use a fresh directory.

```sh
work=$(mktemp -d)
cp "$model"/setup_inputs.py "$model"/sources.csv "$model"/prep.py "$model"/build.py "$model"/bound.py "$model"/runner.sh "$model"/min.mdp "$model"/eq.mdp "$model"/md.mdp "$model"/verify_runs.py "$work"/
cd "$work"
python setup_inputs.py
python prep.py > prep.log
python bound.py > bound.log
sh runner.sh bound > bound/runner.log 2>&1
python -c 'from verify_runs import Path,verify; print(verify(Path("bound")))'
```

In the original run, the pump2 directory and input files were copied from the eight-run preparation. The local archive has the original trajectories. The box, preparation and main measurement are in bound/box.gro, bound/eq.xtc and bound/md.xtc.

# Sarcolipin model preparation and simulation

## Question

Does the model recover known contacts between rabbit sarcolipin and rabbit SERCA1a after a short displacement and rotation? We compared one segment with a shuffled copy at four angles. The starting model already uses the measured location and tilt of the helix. This is a local test of contact recovery. It cannot establish a binding preference across different sites on the pump.

## Public inputs

We used [4H1W](https://www.rcsb.org/structure/4H1W) and [the same structure in its membrane orientation](https://storage.googleapis.com/opm-assets/pdb/4h1w.pdb). Chain A is SERCA1a. Chain B is sarcolipin. The [source table](sources.csv) gives the URLs and SHA-256 checksums for the two structures and four [Martini 3 input files](https://github.com/marrink-lab/martini-forcefields/tree/main/martini_forcefields/regular/v3.0.0/gmx_files). A new download of each file matched the saved input.

- [prep.py](prep.py) uses the original HELIX records to identify helical sections. The oriented file lacks those records. The code uses the oriented coordinates. It retains pump positions 52–79, 86–116, 251–320, 746–816, 830–859 and 893–991. The first split excludes missing positions 80–85. The model includes 329 pump residues. It excludes most soluble regions, bound ions, other ligands and water molecules from the experimental structure. The program changes the isoleucine atom name CD1 to CD before conversion.
- The Martini model represents groups of atoms as particles. The pump has 766 particles. A position restraint with a coefficient of 1,000 kilojoules per mole per square nanometre limits pump backbone motion. No position restraint acts on the peptide. The model fixes the secondary structure assignments.
- [build.py](build.py) reads rabbit sarcolipin positions 7–27 from chain B. Each segment has 21 residues and 49 particles. The native order is ELCLNFTVVLITVILIWLLVR. The control order is ELVVITVVLLWCITLLFNILR. The control keeps both charged end residues in place. Python seed 104 determines the order of the 19 interior residues. One shuffled segment is not a verified negative control.
- The initial peptide backbone is an ideal helix. We aligned it with the experimental alpha carbon coordinates for residues 7–27. The line through the centre of the helix parallel to the vector between the first and last four-residue centres defines the rotation axis. Angles are 0°, 90°, 180° and 270°. The zero angle is the aligned model.
- We moved all eight models along the negative y axis of the oriented structure. We tested offsets in 0.25 angstrom steps until every pump to peptide distance exceeded 4.4 angstroms. The first common offset was 9 angstroms. The [placement table](placement.csv) records the minimum distance between particles before adding lipids. The same offset can produce different minimum distances because side chains have different positions.
- INSANE placed POPC lipids, water particles and ions in a 9 nanometre cube. The area setting was 0.63 square nanometres per lipid. We used 0.15 M salt, a pump charge of −10 elementary charges and a neutral peptide. The environment variable INSANE_SEED was 4924 in every run. The generated solvent and lipid positions can differ between systems.
- Each run used [energy minimization](min.mdp), [100 picoseconds of preparation](eq.mdp) and [one nanosecond of measurement](md.mdp). The time steps were 5 femtoseconds and 20 femtoseconds respectively in the two dynamics stages. We set the temperature to 310 kelvin and pressure to 1 bar. The initial velocity seed was 4924. Each run used two CPU threads. At most three runs were active at a time. The run names start with sln for sarcolipin or scr for its control. The number indicates the angle in degrees.

## Repeat the simulations

Use a fresh working directory. The original environment used Python 3.13.5 with the [listed packages](python-packages.txt), GROMACS 2025.4 from conda-forge, and curl. Activate the Python and GROMACS environments first. Check that gmx, insane and martinize2 are on the executable path. Set model to the absolute path of this directory. The following commands copy the code and parameters. They leave the original results unchanged.

```sh
work=$(mktemp -d)
cp "$model"/setup_inputs.py "$model"/sources.csv "$model"/prep.py "$model"/build.py "$model"/runner.sh "$model"/runall.py "$model"/min.mdp "$model"/eq.mdp "$model"/md.mdp "$work"/
cd "$work"
python setup_inputs.py
python prep.py > prep.log
python build.py > build.out
python runall.py > runall.log
```

The script [runall.py](runall.py) invokes [runner.sh](runner.sh) for each system. The files box.gro and sys.top define the initial box and the system description. Each run records protein coordinates in eq.xtc and md.xtc. The first file has 41 frames. The second has 101 frames. Frames in one run are related. A new simulation can produce different coordinates. For an exact audit, use the original files and the saved checksums. The local archive contains the coordinates. No raw coordinate files are in Git.

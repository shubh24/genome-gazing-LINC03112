# Reproduce the pump comparisons

The tables and code document two exploratory calculations. We repeated the fixed structure calculation and independently read all eight saved trajectories. We did not run the dynamics a second time. The primary analysis includes time zero. The later check of the preparation used the same runs.

## Check the saved tables

In this directory, run `python3 check.py` with Python 3.11 or later and assertions enabled. This check uses the standard library. The calculation below used Python 3.13.5. The model dependencies are in [python-packages.txt](python-packages.txt).

## Fixed structures

Run `python3 static.py` with Biopython 1.89. This replaces [ranks.csv](ranks.csv) and [shuffles.csv](shuffles.csv). The [site table](sites.csv) contains the selected alpha carbon coordinates in angstroms, residue numbers and chain identifiers used in the original calculation. We retained only the coordinates used by the score. See [4KYT](https://www.rcsb.org/structure/4KYT), [4H1W](https://www.rcsb.org/structure/4H1W), [7BT2](https://www.rcsb.org/structure/7BT2), [6LLE](https://www.rcsb.org/structure/6LLE) and [7W7W](https://www.rcsb.org/structure/7W7W).

[The script](static.py) contains the exact sequences. The two templates are phospholamban and sarcolipin. We omitted the corresponding template when scoring either of those regulators. We mapped the pump positions near each regulator to each human structure. We tested rotations in 30° steps and axial shifts of −1.5, 0 and +1.5 angstroms. A distance below 4 angstroms to a selected pump alpha carbon excluded a placement. A template contact used an 8 angstrom limit. The BLOSUM62 substitution matrix scores similarity to the template at corresponding contacts. This score does not include a physical energy calculation.

We tested both directions and starting positions within three residues of the most water-repellent 19-residue window. We retained the largest score. For the shuffle test we used the same windows and configurations. We shuffled the 19 residues of the original window 1,000 times with Python seed 101 for each sequence. We counted ties as equal. These tests use the same structures and scores as the initial ranking.

## Molecular dynamics

The model represents groups of atoms as particles. It uses [human SERCA2b 6LLE in a membrane orientation](https://storage.googleapis.com/opm-assets/pdb/6lle.pdb) and the sarcolipin site from [rabbit SERCA1a 4H1W](https://www.rcsb.org/structure/4H1W). The site is an assumption. [prep.py](prep.py) defines the 18 positions and six retained sections of the pump. These include 358 amino acids. We omitted the soluble domains, calcium and other ligands. The model restricts movement of the pump backbone.

[build.py](build.py) defines the four segments. The sequences use residues 24–44 of [pTUNAR](https://www.uniprot.org/uniprotkb/A0A1B0GTB2/entry) and 11–31 of [LINC03112 peptide A](https://conjectures.claude.com/genome-gazing/25). The code uses the mouse pTUNAR precursor. The selected segment is identical in the human reference. Each shuffle uses Python seed 104. The two angles were 0° and 180°. Both members of a pair used the same displacement. It was 10.75 angstroms for pTUNAR and 13.25 and 11.25 angstroms for LINC03112 at 0° and 180° respectively.

INSANE added POPC lipids, water particles and salt at 0.15 M. The initial box had sides of 9 nanometres. [GROMACS](https://www.gromacs.org/) 2025.4 used the [Martini 3 files](https://github.com/marrink-lab/martini-forcefields/tree/main/martini_forcefields/regular/v3.0.0/gmx_files). The settings were 310 K and 1 bar. The stages were [energy minimization](min.mdp), [100 picoseconds of preparation](eq.mdp) and [one nanosecond of measurement](md.mdp). The early constraint warnings occurred in minimization. All eight runs met the minimization threshold. The later stages finished without these warnings.

## Repeat the audit from the saved files

The separate local audit archive contains 315 files and a manifest. It excludes the software environments. The trajectories and third-party input files are outside Git. [audit.sha256](audit.sha256) gives the hash of the manifest. Set the variable `archive` to the archive directory. Use a working copy for any program that writes outputs.

```sh
here=$(pwd)
(cd "$archive" && shasum -a 256 -c "$here/audit.sha256" && shasum -a 256 -c SHA256SUMS)
work=$(mktemp -d)
cp -R "$archive"/. "$work"/
(cd "$work" && python3 audit.py)
python3 stages.py "$archive"
python3 check.py
```

[audit.py](audit.py) writes the main tables in the copy. [stages.py](stages.py) rechecks the manifest, reads the original box, minimized positions and 41 preparation frames per run, then checks 808 main frames against the saved counts at four distances. Both programs use the nearest distance across periodic boundaries. Each site position counts once if any particle is closer than the threshold to a peptide particle. The primary threshold is 0.60 nanometres. Counts use distinct positions, not the number of particle pairs.

To repeat the dynamics from the saved starting boxes, use the copy, activate GROMACS and run the following command. This replaces results in that copy. The exact starting boxes are important. Generating new lipid positions can change the result.

```sh
(cd "$work" && for run in pt0 pt180 scr0 scr180 li0 li180 lscr0 lscr180
do
  sh runner.sh "$run" || exit 1
done)
```

The saved pump topology is in pump2. The first attempt split residues incorrectly and was discarded. The accepted preparation renamed ILE CD1 to CD before conversion. The topology headers record the martinize2 commands. The accepted peptide conversions used the default bond factor except for the shuffled LINC03112 segment, which required 0.95. The final build script uses 0.95 for all future builds. Use the saved boxes to repeat this particular test.

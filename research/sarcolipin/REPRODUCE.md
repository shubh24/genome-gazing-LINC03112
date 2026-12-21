# Verify the model results

From this directory with Python 3.11 or later and assertions enabled, run the following checks. These use the saved tables and the standard library.

```sh
python3 check_pairs.py
python3 quality_check.py
python3 check.py
python3 chart.py
```

## Experimental comparison

Download [4H1W](https://files.rcsb.org/download/4H1W.pdb) and [3W5A](https://files.rcsb.org/download/3W5A.pdb). The latter is a separate structure with two pump chains and one sarcolipin chain. We used chain B with C. Chain A had no pairs within the threshold for this peptide section. We matched positions by number and checked the amino acid at each position. We used the same 0.80 nanometre alpha carbon threshold in both structures. The second structure had 24 pairs. The first had 28. They shared 20.

```sh
here=$(pwd)
structures=$(mktemp -d)
curl -fsSL https://files.rcsb.org/download/4H1W.pdb -o "$structures/4h1w.pdb"
curl -fsSL https://files.rcsb.org/download/3W5A.pdb -o "$structures/3w5a.pdb"
(cd "$structures" && shasum -a 256 -c "$here/structures.sha256")
python3 compare.py "$structures"
```

## Trajectories

Follow [the eight-run procedure](METHODS.md) and [the extra run](BOUND.md) in separate directories. Set models and bound to their absolute paths. Each must contain the pump2 directory and the simulation folders. For the original local archives only, verify each manifest and its contents first. The local archives contain 321 and 65 files listed in the respective manifests. Raw files are outside Git. New runs can give different results.

```sh
here=$(pwd)
(cd "$models" && shasum -a 256 -c "$here/audit.sha256" && shasum -a 256 -c SHA256SUMS)
(cd "$bound" && shasum -a 256 -c "$here/bound.sha256" && shasum -a 256 -c SHA256SUMS)
```

Run these commands in a copy of this directory with the [specified dependencies](python-packages.txt). They replace result tables. Use the first set of checks above to compare the original results. The checks include the original numerical results and can fail for new simulations.

```sh
python3 reference.py "$models"
python3 placement_check.py "$models"
python3 lipids.py "$models"
python3 quality.py "$models"
python3 proximity.py "$models"
python3 retention.py "$bound"
```

The [proximity script](proximity.py) counts each of 18 pump positions at most once when any particle is less than 0.60 nanometres from any peptide particle. It also checks the 28 specific backbone pairs at 0.80 nanometres and the 20 pairs shared by both structures. The [main score](PAIRS.md) uses only the 28 pairs. The [independent check](QUALITY.md) aligns all retained pump positions. The main pose diagnostic aligns 18 positions at the site. The angle and centre estimates can differ slightly. The distance counts agree.

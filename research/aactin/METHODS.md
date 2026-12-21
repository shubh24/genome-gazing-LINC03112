# E111 · Methods

Use Python 3.11 or later and curl. From this folder, run `python3 check.py` offline. A fresh download is optional. Use a separate checkout for recalculation. Scripts replace tables. Run these commands from this folder in one shell. Keep the work directory for E112 and E114.

```sh
work=$(mktemp -d)
python3 ranges.py "$work"
python3 frozen.py "$work"
python3 compare.py "$work"
python3 additional.py "$work"
python3 phases.py "$work"
python3 check.py
```

The [source](../afractions/source.csv) is the compressed MaxQuant scan table from the E102 archive. The program verifies the uncompressed SHA-256. It ignores the duplicate file label and selects form 18 within five parts per million. It checks 299 distinct file and scan pairs in 70 runs from ten brains. The index starts at zero after sorting by run name and scan. See [earlier overlap](overlap.csv).

The original collection used [acquire.py](acquire.py), [priority.py](priority.py) and [resume.py](resume.py). The last step gave priority to the six E114 outliers, other unassigned spectra and missing actin runs. We stopped retrieval early. [frozen.py](frozen.py) reconstructs the same 299 jobs but requests only the 82 recorded in [spectra.csv](spectra.csv). This replay helper was written after collection. We checked the saved response hashes before removing local downloads. We have not repeated the download. The archive can return different bytes later.

Check the returned spectrum identifier, scan if supplied, level and arrays. Check agreement between the study charge and the recorded charge. Compare the selected mass divided by charge with the expected value. Allow up to two isotope steps and an error of 0.025 mass units per charge. Report both all usable spectra and those passing these checks.

Use [the E102 rule](../afractions/score.py). Match predicted fragments from both ends to the strongest 50 peaks within 20 parts per million. Require six different cuts and at least 15 percent of their combined peak intensity. Rank by the fraction of possible cuts plus the matched fraction of intensity. Check the 100 strongest peaks separately. All 82 selected precursors had charge two. See the [plan](PLAN.md) for additional rules. The main test compared the modified start of A, actin and ELLAVPDNYK. An additional comparison used the [E115 reference](../atwins/candidates.csv) and the same initial mass tolerance for each scan. Read the E114 times from the saved tables before running the phase comparison.

# How often did the fragment rule recover the two known controls?

20 December 2026. This check reuses the selected human brain spectra from [the main screen](screen.py). It is a separate calculation on the same measurements.

| Control | Spectra in mass window | All passes | Exact unmodified assignments | Of these, passed | Of these, missed |
|---|---:|---:|---:|---:|---:|
| Amyloid beta 40 | 5,210 | 438 | 2,935 | 392 (13.36%) | 2,543 |
| Amyloid beta 42 | 13,417 | 954 | 9,372 | 868 (9.26%) | 8,504 |

Here an exact unmodified assignment means the database sequence and the reported protein form both equal the complete control sequence. The record has no modification label. This does not independently prove its chemical state. When we also include records with a modification on that same chain, 397 of 2,947 and 878 of 9,482 pass. [The counts](control_eval.csv) describe spectra, not people. Some passes have no matching assignment. We cannot treat these as confirmed controls or known errors.

The rule recovered both controls, but missed most individual exact assignments even inside the mass windows. A spectrum can lack sufficient evidence at one or both ends. The percentages do not estimate the chance of detecting A. The calculation excludes spectra outside the mass windows and both controls differ from A in their physical properties.

## Repeat the check

After the main screen, run the following command here with Python 3.11 or later. Use the same temporary folder as the main screen.

```sh
python3 control_eval.py "$w/selected.json"
```

[The script](control_eval.py) checks the mass of each selected precursor within 15 parts per million. It counts each spectrum once per control. It sums the masses of each left and right fragment separately using the [same mass constants](../aintact/review.py). It matches fragment masses within 15 parts per million. The check requires six different cuts or more, at least two matches in each direction and a cut within ten positions of each end. Counts of selected spectra, passes and same-chain assignments must agree with [the main summary](summary.csv). The result file contains aggregate counts only.

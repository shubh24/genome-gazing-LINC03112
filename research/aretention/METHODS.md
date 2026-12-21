# E114 · Methods and checks

Use Python 3.11 or later and curl. From this folder run `python3 check.py` for the offline check. To recalculate, use these commands in a clean checkout. They replace the saved timing tables.

```sh
work=$(mktemp -d)
python3 ../aactin/ranges.py "$work"
python3 compare.py "$work"
python3 check.py
```

The [E102 source](../afractions/source.csv) gives the file hash and size of the MaxQuant scan table. If you already have the [E111 working directory](../aactin/METHODS.md), reuse it and omit the first two commands. No downloads of individual spectra are necessary. The timing comparison uses the scan table for all 299 observations in the mass interval. The early stop in E111 only limits the separate fragment comparison.

The [plan](PLAN.md) gives the selection and the test for a repeated group. We compared the time of each scan to the times of assigned peptides. Groups needed at least three different brains. We aligned 70 runs with 4,736 other peptide sequences. We kept 1,173 additional sequences for validation. After alignment, the median absolute difference from the other runs fell from 0.542 to 0.071 minute. The 95th percentile fell from 1.758 to 0.388 minute. We therefore used the planned minimum tolerance of half a minute. See the [alignment check](alignment.csv).

For each brain, we estimated the reference times using only the other brains. This check placed 124 of 183 actin scans and all 54 ELLAVPDNYK scans near their own [reference times](controls.csv). The other 59 actin scans were too far from either time. A single time estimate missed the second actin group.

The main check used scan times. An [additional check](offset_control.csv) estimated when the signal reached its maximum. Adding the time offset reduced the median gap between repeated scans from 0.110 to 0.031 minute. Subtracting it increased the gap. With this correction the largest separate group had [21 scans from eight brains](apex_windows.csv). This group still occurred near minute 189.

After observing the late group, we checked the [solvent schedule](https://doi.org/10.1093/braincomms/fcac103). We separated the main interval through minute 170 from the return to initial solvent at minutes 186 to 200. This additional analysis was exploratory. We used the original times to define each phase. We also used the original times to compare late scans because alignment was unreliable then. See the [original groups](windows.csv), [late comparisons](late.csv) and [main interval](main_windows.csv).

# Would a wider fragment mass window find A?

20 December 2026. This exploratory check uses the same TopRepo measurements from MSV000093728 as the [original screen](PLAN.md). We knew the original result before this test.

**None of the four predicted forms of A reached four distinct cuts.** We repeated the test at three mass tolerances for the fragments. We kept the mass tolerance for the intact molecule at 15 parts per million (ppm). We counted each spectrum once per target. The 264 pairs for A consist of 100 for unmodified A, 75 for an acetyl group, 53 for one oxygen atom and 36 for both changes.

| Fragment tolerance | Most cuts in any A form | A passing either rule | Amyloid beta 40 passing original rule | Amyloid beta 42 passing original rule |
|---|---:|---:|---:|---:|
| 10 ppm | 2 | 0 | 426 | 912 |
| 15 ppm | 3 | 0 | 438 | 954 |
| 25 ppm | 3 | 0 | 564 | 1,283 |

A cut is a position between amino acids. A fragment can extend from the first amino acid to the cut (b) or from the cut to the last amino acid (y). A cut counts once if both fragments match.

- The original rule requires six or more cuts. At least two b and two y fragments must match. At least one cut must occur within ten positions of each end.
- The relaxed rule requires at least four cuts anywhere with at least one b and one y match. The [complete table](sensitivity.csv) gives both counts for each target.

The control windows contain 5,210 and 13,417 compatible spectra respectively. At 25 ppm the relaxed rule accepts 3,115 and 8,444 of these. More permissive rules can increase chance matches. These counts do not establish correct identifications. The controls cannot show how often a real A molecule would be detected. The test does not cover other intact masses or resolve cellular function.

## Reproduce

Run in this directory with Python 3.11 or later. Use the directory that contains the temporary output of [screen.py](screen.py) as the first argument. The existing [summary](summary.csv) must be present. The script uses only the standard library and the original screen modules.

```sh
python3 -B sensitivity.py "$work"
```

The [script](sensitivity.py) reads selected.json without changing it. It verifies the 15 ppm intact masses, counts distinct file and scan pairs for each target, and uses the original predicted neutral fragment masses. It verifies all six original counts and cut maxima at 15 ppm. It also checks that counts and maxima never decrease as the fragment tolerance increases.

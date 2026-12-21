# E113 · Do the motor neuron spectra support actin or the modified start of A?

**None of 66 spectra passed the fragment test for A.** Of the 66, the study assigned 22 to actin and 24 to other peptides. All 46 passed the initial test for the assigned sequence. The remaining 20 had no assignment.

We reused [PXD041543](https://www.ebi.ac.uk/pride/archive/projects/PXD041543) from [E106](../aneuralfractions/README.md). This is a separate study from the [adult brain comparison](../aactin/README.md). The [study team](https://doi.org/10.1007/s00401-023-02611-y) grew human motor neurons from 12 cell lines. One sample type, the lysate, contains most of the cell material after removal of nuclei and debris. The other contains more material from nerve endings.

## How many measurements did we check?

We tested one possible form of the first ten amino acids of A. It has an acetyl group at the start and additional oxygen on methionine. It has the [same elemental formula](../aformula/README.md) as the unmodified actin piece EITALAPSTMK. The study's mass assignments alone cannot tell the two apart.

| Source | Actin | Other sequences | No assignment | Total |
|---|---:|---:|---:|---:|
| E106 table, 48 runs at this mass | 234 | 135 | 71 | 440 |
| First 24 runs checked here | 106 | 64 | 41 | 211 |
| Spectra available for this test | 22 | 24 | 20 | 66 |
| Spectra with consistent mass and charge | 18 | 21 | 12 | 51 |

The [plan](PLAN.md) changed when the download stalled. We stopped collection after the first 24 complete scan lists. They include both sample types for all 12 lines. The 3,155,797 scans in this subset included 1,614,192 with a usable mass and charge. Of the 211 scans in the mass interval, we selected all 89 from the first 12 lysate runs. In the next 12 runs we selected every unassigned scan. We also selected one actin assignment and one other assignment per line when available. We used the smallest absolute mass error within each group. This gave 44 additional selections.

**We retrieved 66 of the 133 selected spectra before the stop.** These came from 12 runs and ten lines. Sixty came from lysates and six from the second sample type. We cannot use this subset to estimate detection rates or compare the two sample types. All 20 unassigned spectra overlap the earlier test of 71 unassigned spectra in E106. The 46 assigned spectra add fragment comparisons from the same study. No new donors entered this test.

## Could actin explain unassigned scans?

Thirteen of 20 passed the initial test for actin. Six met the stricter additional checks below. The six came from only three lines and three combinations of run, reported mass and charge. Repeated scans can represent the same material. This check does not confirm the identity of any individual molecule. We did not test for a weaker second peptide in these samples. Neither an actin assignment nor a mass match establishes that actin binds A.

[Full counts](full_counts.csv) · [Scan list coverage](coverage.csv) · [Selected records and hashes](sources.csv) · [Summary](summary.csv) · [Fragment scores](scores.csv) · [Repeated scans](repeats.csv) · [Earlier results](earlier.csv)

## How to reproduce the comparison

Use Python 3.11 or later and curl. From this folder run `python3 check.py` to check the saved tables offline. The following optional commands replace the tables. Use a clean checkout and empty temporary directory. The last 24 runs are outside this calculation.

```sh
work=$(mktemp -d)
python3 fetch_scans.py "$work" 42
python3 extract.py "$work" 24
python3 fetch_spectra.py "$work"
python3 compare.py "$work"
python3 check.py
```

The first command after directory creation requests 42 compressed blocks. The next command checks the summary against the earlier [file hashes](../aneuralfractions/sources.csv). It extracts the rows for the first 24 runs in summary order. We used form 5 of the E106 list. We required an initial mass within five parts per million of that form. The spectrum download uses the [66 saved selection numbers](frozen.txt) in the original order, starting at one. Later changes to a public response can change its file hash. No complete second download was made.

We compared A with all seven other [sequences](candidates.csv) assigned within this interval in E106. For each sequence we used the [E106 rule](../aneuralfractions/fragments.py). We took peaks at least 1 percent as high as the strongest peak. Fragment matches required a mass error of at most 20 parts per million. The rule required at least four matched breaks, at least half of all possible breaks and more than the best of up to 99 rearranged sequences.

The additional check followed inspection of early results. It required a pass under both [E102 rules](../aactin/METHODS.md), a mass within five parts per million of the candidate and at least three cuts with a fragment specific to that candidate among the eight sequences. It also required consistent charge and a mass per charge difference no greater than 0.025 after a correction of up to two isotope steps. This comparison tests an exploratory rule. It does not estimate a false discovery rate.

# What else could explain the best matches for A?

20 December 2026. This follow-up reuses the [human brain screen](screen.py) and its [saved counts](cut_counts.csv). We knew the two strongest matches for unmodified A had assignments to neurogranin. We then checked **every** spectrum with two or more matching cuts for any of the four forms of A.

**The same peaks fit two sequences.** In both unmodified A candidates, the peaks at cuts 22 and 23 also fit the reported neurogranin fragment. Neither candidate had evidence from fragments that retain the beginning of A.

| A form | A cuts | Other assignment | Other cuts | Intensity rank of the A mass | A cuts with any remaining peak |
|---|---:|---|---:|---|---:|
| Unmodified | 3 | Neurogranin, Q92686 | 6 | 6 of 8 | 1 |
| Unmodified | 2 | Neurogranin, Q92686 | 8 | 8 of 9 | 0 |
| Added oxygen | 2 | Amyloid precursor protein, P05067 | 10 | 2 of 7 | 2 |

Each measurement included several possible precursor masses. A precursor is the molecule before it breaks into fragments. The strongest reported precursor in each case fit the alternative. The intensities were approximately 23, 44 and 1.9 times those of the respective estimates near A. Different molecules can contribute to a single measurement. The alternatives do not exclude A. The two remaining cuts for the added oxygen form fall below the [planned criteria](PLAN.md).

## Method and reproduction

Use the same TopRepo human v1.2.0 records for MSV000093728 as the main analysis. Run `python3 competition.py "$w"` in this directory after the main screen. Use its temporary directory containing selected.json and the source chunks. The script uses the same Python environment. It checks [chunk hashes](chunks.csv) and the matching record against the original selection. No participant or file labels enter the [result table](competition.csv).

Use the reported sequence when the annotated form has the same unmodified letters. All three passed this condition. Match each predicted neutral mass to the nearest listed precursor within 15 parts per million. Rank reported intensities within that spectrum. Apply the main fragment rule to both sequences. A cut counts once even if several peaks fit. Mark each measured peak that also fits any predicted fragment from the alternative. Recount cuts with at least one unmarked peak. This additional check was exploratory. These are comparisons to the supplied assignments only. They do not give identification error rates.

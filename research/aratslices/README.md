# E123 · Can we recover the rat slice fragments?

**The 158 signals still have no verified identity.** None met our test for a possible repeat of a named peptide. The timing test missed many known repeats. We cannot use this result as evidence for A.

This test uses the same [rat hippocampal slice study](https://www.ebi.ac.uk/pride/archive/projects/PXD040890) as [E119](../aratpieces/README.md). The study contains 32 instrument runs. We used no new animals. All 158 signals matched the mass of the first ten amino acids of rat A, with or without chemical changes. None measured the full chain.

## What happened to the fragment measurements?

The instrument breaks a peptide into smaller pieces. The sizes of those pieces can show which amino acids it contains. MaxQuant combined instrument readings into one entry for each signal. We need the original readings for a sequence test.

We used run NM07, the first run in the NM table. The ZIP file contains one compressed block of measurements of 2,468,776,211 bytes. The ZIP directory gives no direct way to retrieve just the fragments for one signal. We retrieved the smaller instrument index. We checked its integrity and matched its precursor numbers to all ten selected entries in that run. These include three unknown signals and seven named controls. The ten entries correspond to 26 fragment records. The seven fragment records for the unknown signals appear below.

| Combined scan | Instrument precursor numbers | Proposed public indices |
|---|---|---|
| 5733 | 98946 | 203946 |
| 6083 | 14849 | 42052, 42069 |
| 5141 | 63547, 63754, 65077 | 137053, 137075, 137424, 139862 |

The [earlier access test](../aratpieces/METHODS.md) found an unrelated public spectrum at index 5733. We can explain that result. The public index appears to count each survey frame once and each fragmentation event separately. In frame 574, 5,630 earlier fragment records, 97 survey frames and six earlier positions give index 5733. That position corresponds to precursor 1441. Its mass and time agree with the earlier measurement. This one match helped us derive the rule. It cannot independently validate the rule.

We tried the proposed public indices through [PRIDE PROXI](https://www.ebi.ac.uk/pride/proxi/). We used scan 5734, with the sequence LALFHVEQGK, as the first control. We also tried earlier records for GTSNATRIPAK. The first control requests failed. We recovered two frames for GTSNATRIPAK and one frame for unknown signal 6083. All three had the exact expected time, mass and charge. The [index table](index.csv) lists all proposed indices.

The [fragment test](scores.csv) gave the following results for the 100 strongest peaks.

| Public index | Expected sequence | Matching cut positions | Matched intensity |
|---|---|---:|---:|
| 24264 | GTSNATRIPAK | 7 of 10 | 7.8% |
| 24312 | GTSNATRIPAK | 6 of 10 | 5.9% |
| 42052 | First ten amino acids of A with two chemical changes | 0 of 9 | 0% |

The controls had too little matched intensity to pass the 15% threshold. We recovered only one of the two frames for signal 6083. We cannot exclude A from this result. The [request log](requests.csv) lists completed attempts. The [spectrum table](spectra.csv) distinguishes missing responses from records without a completed test.

## Could some signals repeat known measurements?

A liquid separates peptides before the instrument measures them. A repeat signal can have the same mass, electric charge and time of arrival. Two different peptides can also pass that test.

We checked the [times](times.csv) in both MaxQuant tables. We required the same run, charge and predicted form of A. We allowed a mass difference of five parts per million and a time difference of five seconds. Each record counts once per comparison, even if it has several possible matches.

| Unknown signals | Total | At least one named mass match | Also within five seconds |
|---|---:|---:|---:|
| One precursor number | 100 | 70 | 0 |
| Several precursor numbers | 58 | 45 | 0 |
| All | 158 | 115 | 0 |

Of the 158 signals, 80 had another unknown signal with the same charge and a similar mass in that run. None of these pairs fell within 30 seconds. The [counts](counts.csv) include wider windows and the [nearest matches](nearest.csv) show the differences. Timing uses the reported peak center. The individual instrument readings can occur several seconds before or after it.

We then extended the comparison to all named entries, including those just outside the initial mass range. This gave 122 unknown signals with at least one mass match. None fell within 15 seconds. With twice the mass tolerance, one pair fell within five seconds. In NM run 2, scans 4800 and 4799 differ by 6.40 parts per million and 2.07 seconds. This pair fails the initial test. The [extended comparison](extended.csv) cannot establish whether the two sequences match.

## How good is the time test?

The original group of 317 entries contained no pair of identical named sequences with the same modification, charge and run within five parts per million. We added a [control](controls.csv) with all forward assignments from the two tables. We used charges two through eight. We counted each pair once.

| Pairs with similar mass, equal charge and the same run | Pairs | Within five seconds |
|---|---:|---:|
| Same reported sequence and modification | 11,194 | 3,638 (32.5%) |
| Different reported sequences | 59,778 | 212 (0.35%) |

Most repeat assignments failed the five-second test. A measurement can combine several readings. The same peptide can also produce separate peaks. The control rates describe this study and cannot give a probability that any unknown signal is A.

The next useful test needs actual fragment peaks. First recover a strong control from NM07. An alternative is to extract the full instrument file and use the precursor numbers directly. A match to the first ten amino acids alone would leave the rest of the chain untested.

[Plan and added controls](PLAN.md) · [Reproduction](METHODS.md) · [File checksums](sources.csv) · [Offline check](check.py)

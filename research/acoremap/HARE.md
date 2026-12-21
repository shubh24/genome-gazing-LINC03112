# E117 · Does another snowshoe hare have the same sequence?

**Yes. The 2026 genome contains two exact matches to all 129 letters in the 2019 record.** One is on chromosome Y. The other is on a scaffold, an assembled section of DNA that has no assigned chromosome. These hits cannot establish how many functional copies exist.

| Assembly | Biological sample | Record and coordinates, including the stop |
|---|---|---|
| [GCA_004026855.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_004026855.1/) | SAMN07678042 | [PVJM010122560.1, 2527–2655](https://www.ncbi.nlm.nih.gov/nuccore/PVJM010122560.1?from=2527&to=2655) |
| [GCA_055471105.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_055471105.1/) | SAMN50926889 | [CM144497.1, 14852–14980, reverse strand](https://www.ncbi.nlm.nih.gov/nuccore/CM144497.1?from=14852&to=14980) |
| Same 2026 assembly | Same sample | [JBUQDJ010000066.1, 420302–420430](https://www.ncbi.nlm.nih.gov/nuccore/JBUQDJ010000066.1?from=420302&to=420430) |

[Ulbing and colleagues](https://doi.org/10.1093/jhered/esag020) describe the chromosome assembly. We used the principal assembly. The [second assembly from the same sample](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_055471055.1/) would not give a third animal.

The Y hit also matched 500 of 500 letters before the 2019 interval and 405 of 500 after it. The unplaced hit matched 315 of 500 before and 209 of 500 after. These counts compare the letters at the same offsets without allowing gaps. Two other Y regions differed by 14 and 16 DNA letters from the older sequence. Both started with TGT instead of ATG at the aligned start. They do not establish two more proteins.

We also checked all 1,001,272,854 continuous sequences of 42 predicted amino acids without a stop or unknown letter in this assembly. Of these, 596,536 started with methionine and had a stop immediately after the 42 amino acids. The two full DNA matches also gave the strongest predicted peptide matches, each with 33 of 42 human amino acids. The best match on the assembled X chromosome had 14. No other scaffold had a match above 15.

These observations support the DNA result in two separate samples. They leave uncertainty about the history of the copies, assembly errors in repeated regions, an unassembled X region and a possible interrupted gene. The search cannot establish translation or a biological effect.

[DNA search counts](hare_counts.csv) · [Candidate sites](hare_sites.csv) · [Protein predictions](hare_predictions.csv) · [Per-scaffold controls and counts](hare_scaffolds.csv) · [Sources](hare_sources.csv) · [Methods](METHODS.md)

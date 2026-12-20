# Can we see any of the five changes in RNA?

**No alternate base passed this screen. The saved RNA reads favor the reference sequence. We cannot rule out a change.**

We checked 240 retained candidate reads from the [six RNA runs](../../rna-pairs/pairs.csv) in [GSE100007](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE100007). These runs cover three stages of a culture experiment. We have no evidence that this experiment included carriers. The runs do not represent a population screen.

## Results

We required an exact match to ten letters on each side of each [candidate change](../natural/README.md). We read the central letter separately. We compared raw reads in the expected RNA direction with the reverse strand of GRCh38. The table uses DNA letters on the forward strand. One opposite-strand read at rs1313712262 is excluded. Each read can cover more than one site. Repeated sequences count each time.

| Change | Reference reads | Alternate reads | Reference reads that would still pass the original screen after substitution |
|---|---:|---:|---:|
| rs1313712262 C to T, stop at 30 | 24 | 0 | 9 |
| rs2046169077 G to T, stop at 26 | 18 | 0 | 6 |
| rs2046169514 A to G, altered start | 2 | 0 | 1 |
| rs1388850902 C to G, altered stop | 4 | 0 | 2 |
| rs2046169388 G to A, stop in B | 14 | 0 | 6 |

The original search required one matching 21-letter section from the reference sequence or a selected RNA join. We changed only the central letter in each reference read and repeated that filter. Many altered reads would fail. This test measures bias in the retained fragments. It cannot recover discarded reads or estimate a population frequency. The [eight- and twelve-letter flank checks](counts.csv) also gave zero alternate matches.

RNA levels, repeated reads, short matches, X and Y overlap and lack of base quality scores limit this test. We did not infer DNA genotypes, link reads to individuals or test health outcomes. Absence of RNA from one copy could hide a DNA change.

## Reproduce

Follow the matched RNA section of the [original procedure](../history/early.md) to create the six .hits files. Run `python3 check.py` here or supply the folder with those files as the first argument. This check processes the original saved candidates only.

For a future raw scan, `python3 balanced.py > keys.txt` produces paired 21-letter search strings for both versions at each site. Each pair uses the same ten reference bases on either side. Use these keys with [scan.c](../../rna-pairs/scan.c) on the original 51-letter reads in this library orientation. The flags use successive powers of two in the order of [variants.csv](../natural/variants.csv), reference first. Multiple sites can match one read. Only the G to T change at rs2046169077 is in this test. Check each bit separately. This approach still misses reads with differences in the flanks.

We ran `python3 balanced.py --test` with Python 3 and a C compiler. Both alleles at all five sites passed the synthetic orientation and flag tests. We did not repeat the full archive scans. A positive result would require independent DNA confirmation and a check for other locations that match the same read.

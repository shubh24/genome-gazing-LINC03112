# Methods for the ape and monkey comparison

The [plan](PLAN.md) gives the question and prediction. The search limits, selected assemblies and extension of the search regions were exploratory. We did not calculate a significance level. A species is the unit in the primary counts.

## Source data

- Human DNA comes from [the saved hg38 chromosome X sequence](../../rna-pairs/locus.json). The region of A is 2,584,026 to 2,584,154 on the minus strand. The coordinates include both ends and start with 1.
- [GenArk](https://hgdownload.soe.ucsc.edu/hubs/primates/assemblyList.json) lists the primate references. [panel.csv](panel.csv) fixes the 33 nonhuman assemblies. A row with `check` is an extra assembly. The other rows and human form the planned primary set. We looked for available X chromosomes and for specific fragments that contained the locus in earlier alignments.
- [intervals.csv](intervals.csv) gives 44 DNA regions, their sequence accessions, coordinates and SHA-256 checksums. We used [the UCSC sequence API](https://genome.ucsc.edu/goldenPath/help/api.html) with the full assembly and sequence accessions. Here the first base is 0 and the end is excluded. The checksums use uppercase DNA with no line break. We used the API after some direct file requests timed out.
- [The hg38 Cactus alignment](https://api.genome.ucsc.edu/getData/track?genome=hg38;track=cactus447way;chrom=chrX;start=2583950;end=2584420) identified probable regions for *Hylobates pileatus*, *Hoolock leuconedys* and *Nomascus siki*. [E002](../evolution/report.md) supplied sites for *Cercocebus atys*, *Cebus imitator* and the older *Macaca nemestrina* reference. These regions use known locations. They cannot count as new independent discovery of those sites. We retrieved DNA directly from the assemblies and repeated the search.
- The [saved E002 calls](../evolution/frames.csv) let us check the new calculations. These include the same human record twice. We count human once. We also check green monkey and pig-tailed macaque in older assemblies.

## Repeat the calculation

Run in this directory with Python 3.9 or later and curl. The offline check uses only Python and the repository.

```sh
python3 check.py
```

To download the DNA and repeat the search, run these commands in this directory. They overwrite the result tables. The saved DNA uses 340,400,000 bytes outside the repository.

```sh
work=$(mktemp -d)
python3 api.py "$work"
python3 analyse.py "$work"
python3 check.py
```

The first command with `api.py` checks all 44 DNA checksums. Add `--verify-aliases` to verify the original chromosome names from the GenArk alias tables as well. This step also checks the region list. The optional alias check depends on the current GenArk names. The pinned DNA queries do not need that lookup.

## Locate A

1. [fetch.py](fetch.py) reads the GenArk names. [api.py](api.py) lists the regions. For named X chromosomes we started with the first 6 million bases. We extended seven searches to 20 million bases. We also searched the first 6 million bases of the available primary ape Y chromosomes. We added the last 20 million bases of four Y chromosomes. We used short intervals on six named fragments. The exact intervals appear in the table.
2. [locate.py](locate.py) tests both strands. It seeks a 14-base exact match to human A at any offset in 12, 36, 60, 84 or 106. For this step, the first base of A is 0. The search does not require either start triplet. It can favor human-like DNA. It requires at most 18 differences in offsets 7 to 128 and no alignment gaps there. The candidate's left coordinate must be at least 1,100 bases from the interval ends.
3. [analyse.py](analyse.py) orients each candidate in the direction of the RNA. It compares DNA outside the two starts with human DNA. The ranges are −500 to −136 and +129 to +449, inclusive. Each side must have at least five different matching strings of 12 letters. The smallest counts in the primary set were 38 and 37. A unique match in a searched region supports identification of the locus. It cannot exclude a second copy elsewhere in the genome.
4. A primary assembly must have one accepted match outside Y. Separate Y matches and extra assemblies go to [alternates.csv](alternates.csv). [status.csv](status.csv) records assemblies without a suitable interval or without a match. Neither outcome means that the locus is absent. No candidates failed the flank test or had multiple matches outside Y in the tested regions.

## Locate B and check both starts

Align the 200 bases immediately before each A to the corresponding human DNA. Use a global alignment with cost 1 for each substitution, insertion or deletion. During traceback, resolve ties by diagonal first, then a gap in the query, then a gap in the human sequence. Map the three human B positions, −106 through −104. Check that they remain contiguous. Keep their actual distance, the triplet at fixed −106 and all ATGs in the 129 bases before A. No aligned B triplet in this matched set was different from ATG. Repeated letters can make an alignment uncertain.

[sites.csv](sites.csv) stores the two short derived regions for each hit. [primary.csv](primary.csv) and [alternates.csv](alternates.csv) store both windows in the direction of translation. Each window has 10 letters before the start and 7 from the start. Within a window the start uses +1 through +3. There is no zero. The main comparisons use −3, +4 and exact identity of both 17-base windows. The full-window result depends on the chosen window size.

For the stop calculation, use distance in bases from the first letter of A. This letter has offset 0. Translate the consecutive DNA from the aligned B triplet through the last complete group within the 129 bases of A. Use the standard genetic code. `first_B_stop_from_A` identifies the first base of a stop. `B_aa` excludes that stop. Empty fields mean that the test region ended first. `codon38` uses A letters 112 to 114. `triplet113` uses letters 114 to 116. These positions overlap by one base. The second triplet only acts as a stop for B if it lies in the B reading frame and no earlier stop intervenes.

The local checksum covers 800 bases before A, the 129 bases of A and 800 bases after A. [check.py](check.py) checks windows, distances, starts, stops, counts and agreement with E002 from the short records. Repeat the full download to check the longer flanks. The test assumes the DNA is continuous in RNA. It cannot establish RNA structure, start choice or protein production.

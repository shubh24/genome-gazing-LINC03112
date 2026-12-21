# E126 · Methods and reproduction

[Question and results](README.md) · [Plan](PLAN.md) · [Source files and checksums](sources.csv)

## Repeat the checks

Run from this directory with Python 3.11 or later and its standard library. We used Python 3.13.5. The offline check reads the retained counts. It verifies eligibility totals, consistency of the known-gene controls, the main result, ratios and the earlier calibration. It does not reprocess reads or regenerate the bootstrap intervals.

```sh
python3 check.py
```

For a full run use a C++17 compiler, zlib and curl. Reserve 2 GB of temporary space. These commands overwrite the E126 tables. Run them in a clean copy. If E122 has already saved a complete SRR9596299.fastq.gz, place it in the temporary folder before running fetch.py. The original analysis shared that file with E122.

```sh
set -e
w=$(mktemp -d)
python3 fetch.py "$w"
python3 model.py "$w"
c++ -std=c++17 -O3 scan.cpp -lz -o "$w/scan"
"$w/scan" "$w" "$w/SRR9596299.fastq.gz"
python3 count.py "$w"
c++ -std=c++17 -O3 resample.cpp -o "$w/resample"
python3 effect.py "$w"
python3 check.py
```

After the checks remove only the temporary folder with the raw files and intermediate tables. We kept the source code, derived counts and checksums.

## Counts and sample reuse

We used one rat hippocampus monosome library from [Biever and colleagues](https://doi.org/10.1126/science.aay4991). A monosome is one ribosome. SRR9596299 has 31,248,323 reads with 52 letters each. [E008](../pause/report.md), [E072](../animalstarts/README.md) and [E122](../arattarget/README.md) use all or part of this run. Here the outcome is a comparison of other coding sequences. We collected no additional animals. LINC03112 has no role in the choice of positive reads.

[NCBI release GCF_015227675.2-RS_2023_06](https://www.ncbi.nlm.nih.gov/refseq/annotation_euk/Rattus_norvegicus/GCF_015227675.2-RS_2023_06/) supplies 73,715 rat coding sequence records. [model.py](model.py) selected nuclear chromosome records with RefSeq NP_ protein identifiers and gene IDs. We required a complete uninterrupted reading frame, ATG, one terminal stop, only standard DNA letters and at least 75 amino acids. Of 20,301 suitable records, we selected the longest per gene. Accession order broke ties. The [17,746 selected genes](selection.csv) cover 22 chromosomes. Other gene versions can be present in the sample.

## Calibration and mapping

[The original method](../arattarget/METHODS.md) includes the trimming check. E122 used start positions on rat chromosomes 1 and 10 and selected two tag offsets in the complete file. For each offset the count at the peak was at least 1.4 times the second count. The maximum was at 15 letters from the raw read start. We fixed both offsets before measuring any pairs. Estimated P positions have uncertainty. A one-codon error does not change the reading frame.

[scan.cpp](scan.cpp) found the first ATCGTA starting at or after raw position 27, counting from zero. We used tag offsets 38 and 39. The insert begins at 3 and ends just before the five letters that precede the tag. The estimated P position is therefore 12 letters from the start of a 30- or 31-letter insert.

- The first 30 letters had to match exactly one place in the selected sense coding records. We rejected the position if that word also matched any other gene in the 73,715-record file. Other versions of the same gene could share this word. We also required the full insert to agree, including the last letter for 31-letter inserts. We used no separate quality cutoff.
- Each position had to allow both lengths. The first 31 reference letters could not contain the complete tag starting at insert offset 24 or 25. This avoids definite early tag detection. A tag could still overlap the proposed random letters. The rule does not remove every possible end bias.
- The results are unique within these coding records under this rule. A match to an untranslated region, an unannotated RNA, a contaminant or a different genomic location could escape this check. Requiring exact reads can miss natural variants.
- Both lengths together gave 5,780,912 tagged reads and 1,663,896 exact assignments. In [mapping.csv](mapping.csv), other_or_ambiguous includes missing words, shared matches, length boundaries and the internal tag exclusion. Five exact matches had a nonstandard letter in a proposed label.
- The main count includes repeated reads. For the first duplicate check, retain each combination of gene, position, length and seven proposed random letters once. Use offsets 1 and 2 and the five letters preceding the tag. Exclude a label with a nonstandard letter. The second check limits each position to one observation per length. Label collisions and sequencing errors prevent an exact count of molecules.

## Site selection

[count.py](count.py) places the first amino acid at position 1. If the chain contains n amino acids before its stop, eligible P sites are positions 17 to n−17. The P codon and the following codon must both be more than 15 positions from either end. Both insert lengths must be possible at the P position, one and two letters later, and every codon from five before to five after. The same test applies to all 20 amino acids before an alanine or valine.

The [frame control](calibration.csv) uses all mapped interior positions. It also checks positions 45 to 21 bases before the first base of the stop, including both ends. Frame 0 is the first letter of a known codon. The two bounds leave unequal numbers of possible positions in each frame at the end. We compare rates per possible position there. The numbers of interior reads in frame 0 were 384,615 of 667,602 for length 30 and 417,103 of 826,533 for length 31. Frames 1 and 2 have different strengths for the two lengths.

[sites_DA.csv](sites_DA.csv) and [sites_DV.csv](sites_DV.csv) retain all eligible pairs. Gene is the public NCBI rat GeneID. Position is the index of D. Previous and plus3 are the amino acids one before and three after D. P, next and after are the three DNA triplets from D onwards. r30 and r31 count raw reads. u30 and u31 count distinct proposed labels. frame1 and frame2 give the raw reads at offsets of one or two bases. Columns m5 through m1 and p1 through p5 give raw reads in frame 0 at the ten neighboring codons.

## Within-gene comparison

[effect.py](effect.py) divides each gene by its D spelling, GAC or GAT. For each group with both choices, let A and V be the numbers of available D–A and D–V sites. Let a and v be the respective reads in frame 0. We use the following matched rate ratio.

```text
sum over groups of a × V / (A + V)
----------------------------------
sum over groups of v × A / (A + V)
```

This weights each group by the opportunity for comparison. It does not require adding a read to a zero. The [paired table](paired.csv) includes all 7,840 groups in 6,664 genes. Genes with no signal contribute zero to both sums. The calculation of the local contrast substitutes the total count over the 11 positions for A and V. It therefore requires nearby or centered signal on both sides. This is a secondary comparison. For the flanks alone, use the ten neighbors as exposure.

In [effects.csv](effects.csv), model GAC_GNG uses GAC GCG versus GAC GTG. GAC_GNG_GAC adds the same GAC at the third codon. GAT_GNG starts with GAT. GCG and GTG differ only at their middle base. DxD holds the third amino acid at D. DxD_same_next additionally matches its spelling. Third_base matches the final letter of the second codon. Rat_vs_human_codons compares GAC GCG with GAT GTG and the triples add a fixed GAC. These are spelling contrasts among rat genes. [same_next.csv](same_next.csv) separately compares the two D spellings with the next triplet fixed. No row can establish a species effect.

[resample.cpp](resample.cpp) draws the same number of genes with replacement 4,000 times for each estimable ratio. It keeps all paired groups of one gene together. The seed is 126959, using MT19937 and rejection sampling for uniform indices. The lower and upper bounds use the nearest ranks at 2.5% and 97.5%. Empty samples are excluded. Draws with a positive numerator and zero denominator count as infinite. Blank limits or ratios indicate missing information. If either arm has no reads we suppress its ratio and interval.

We also report the range after removing one gene at a time and a large-sample check. Let x and y be each gene's weighted contributions to numerator and denominator. Divide each contribution by its sum across genes, then subtract the two resulting shares. The approximate standard error of the log ratio is the square root of the sum of squared differences times n/(n−1), where n is the number of paired genes. Approximate bounds use 1.96 times that error on a log scale. [Other P-site comparisons](other_P.csv) use this approximation. [All secondary comparisons](effects.csv) are exploratory. Intervals do not correct for multiple comparisons. Genes share a library and experimental errors. These intervals do not measure uncertainty across animals.

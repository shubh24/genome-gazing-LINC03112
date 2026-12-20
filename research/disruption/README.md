# Do larger human losses or animal sequences show what happens?

We found no confirmed loss of both functional copies with an outcome attributable to these 129 letters. See the separate [human small variant results](../natural/README.md) for the two early stops.

## Human deletions

The [UCSC ClinVar copy number track](https://api.genome.ucsc.edu/getData/track?genome=hg38;track=clinvarCnv;chrom=chrX;start=2584025;end=2584154) returned 104 records. We retained 70 copy number loss records and one deletion. All 71 reported intervals span the full sequence. These records do not count unique people. The [smallest interval](https://www.ncbi.nlm.nih.gov/clinvar/variation/150040/) covers 1,982,244 bases. The UCSC entry lists 26 genes. This interval cannot isolate the effect of LINC03112. These reported boundaries can be uncertain. We used the UCSC data. We later recovered the [original clinical submission through the NCBI API](../copyloss/README.md).

The [saved table](losses.csv) gives the accession and reported GRCh38 positions, inclusive. No clinical records for individuals are included. The X and Y sequences are in a shared region. Loss on one chromosome does not establish loss of all copies.

## Animal check

We revisited all 51 nonhuman assemblies that cover some part of the [original alignment](../history/early.md). The [table](animals.csv) includes the earlier exclusions. Three have missing blocks. Two have discontinuous coordinates. Eight have gaps in the alignment. The 38 clean projections retain the expected start and stop. For projections with gaps, the script groups letters from the first aligned base. This can use the wrong reading frame. These are leads only.

The old zebra finch reference taeGut2 was an instructive case. It has 130 aligned letters on chr1 at 35,184,420–35,184,550 using zero-based coordinates with the end excluded. The prediction stops at position 35. The [UCSC mapping](https://hgdownload.soe.ucsc.edu/goldenPath/taeGut2/liftOver/taeGut2ToGCA_009819655.1.over.chain.gz) gives the opposite orientation on chr2 in GCA_009819655.1. One old base has no matching coordinate. The [newer sequence](https://api.genome.ucsc.edu/getData/sequence?genome=GCA_009819655.1;chrom=chr2;start=80526763;end=80526892) has 129 letters. It predicts all 42 human amino acids exactly. The remaining DNA also differs at 17 positions. We cannot establish why these assemblies differ. The older sequence cannot establish a species-wide loss.

Other incomplete alignments remain unresolved. A convincing case needs independent sequence support, confirmation of the matching locus and a search for an intact second copy. A difference between species alone cannot identify a health effect.

## Reproduce

Run `python3 audit.py` here for the saved data. Run `python3 audit.py --refresh` to download the chain, repeat the coordinate check and refresh the public records. The program uses curl and Python 3.11 or later. The interval in the API request uses a zero-based start and an exclusive end.

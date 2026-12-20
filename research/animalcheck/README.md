# Does chicken lack the proposed peptide sequence?

**No. Chicken reference galGal6 contains an exact match for all 42 human amino acids and a stop.** The matching DNA starts at chr1 position 129,940,512 and ends at 129,940,640, inclusive. This result cannot show that the bird makes the peptide. It gives no health information.

## Why the old comparison missed it

The [earlier projection](../disruption/animals.csv) for galGal4 has 121 letters on chr26. It comes from the first five human alignment blocks. The reverse coordinates give 3,567,265 to 3,567,386 in zero-based coordinates with the end excluded. The [assembly map](https://hgdownload.soe.ucsc.edu/goldenPath/galGal4/liftOver/galGal4ToGalGal6.over.chain.gz) places this interval on galGal6 chr26 starting at 3,626,001. We found no exact match in a 110,000-letter window around it.

We then used the [chicken RefSeq annotation](https://hgdownload.soe.ucsc.edu/goldenPath/galGal6/database/ncbiRefSeq.txt.gz) for DHRSX, XM_015277734.2. We searched both strands from 400,000 letters before the annotated start through the first intron. The [exact match](https://api.genome.ucsc.edu/getData/sequence?genome=galGal6;chrom=chr1;start=129940511;end=129940640) starts 40,468 letters before that transcript. The corresponding [old chr1 sequence](https://api.genome.ucsc.edu/getData/sequence?genome=galGal4;chrom=chr1;start=127994913;end=127995042) consists of 129 unknown letters. The chr26 projection cannot establish loss in this species. The two chromosomes represent different locations.

## Other leads

The short windows near the old pigeon and flycatcher projections had no exact match. Unknown bases occur near the pigeon projection. Long repeated bases occur in the flycatcher window. The search cannot exclude a slightly different peptide, another copy or a gap elsewhere. Neither bird is a confirmed loss.

## Reproduction

Run `python3 check.py` here with Python 3.11 or later and curl. The script uses the saved human reference. It checks both map intervals. It searches for 129 letters that predict the exact human sequence and a stop. [Results](summary.csv) use zero-based starts and exclusive ends. [Input hashes](sources.csv) cover the full compressed files or the uppercase DNA from each API response. No whole animal genome scan was performed.

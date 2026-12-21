# Reproduce E104

Run in `research/aextension`. We used Python 3.13, curl and Infernal 1.1.5. The offline check uses only the Python standard library. It verifies the saved counts and repeats the neuron calculations. It does not run the structure search or retrieve reference genomes.

```sh
python3 check.py
```

## Rebuild the results

Use the prior [neuron files](../initiation/METHODS.md) for GRCh38, UCSC refGene and the mapping index. The [E082 commands](../aend/METHODS.md) give the paths for the saved GSE100007 candidates. Use the [organoid study files](../replication/report.md) and [organoid.py](../replication/organoid.py) for org.locus. This file holds the exon rows from the published GTF. Keep downloads outside Git. Replace the four example paths. The new web inputs are small. The earlier genome and sequencing files are large.

```sh
set -e
work=$(mktemp -d)
analysis=/path/to/initiation-240
old=/path/to/data-containing-stem-neuron-and-aws-runs
org=/path/to/org.locus
ref=/path/to/linc-refGene.gz
curl -fsSL https://rfam.org/family/RF00031/cm -o "$work/secis1.cm"
for n in 2 3 4 5; do
  curl -fsSL "https://rfam.org/family/SECIS_${n}/cm" -o "$work/secis${n}.cm"
done
for t in cactus447way multiz470way; do
  curl -fsSL "https://api.genome.ucsc.edu/getData/track?genome=hg38;track=${t};chrom=chrX;start=2583843;end=2584154" -o "$work/$t.json"
done
python3 rna.py "$work" "$analysis/hg38.2bit" "$org" "$ref" "$(command -v cmsearch)"
python3 compare.py "$work"
python3 footprints.py
python3 partial.py "$analysis" "$old"
python3 check.py
```

## Procedure and limits

1. Use the [E056 starts](../synthesis/starts.csv), [human atlas](../longreads/locus.gtf) and organoid exon coordinates. Join the two reverse-strand exons of each A model. Offset zero is GRCh38 X or Y base 2,584,154. Verify the first 311 bases against the X reference. Translate the RNA from A. Skip only the first stop when testing readthrough. Find every AUG between the stops and its first in-frame stop. This tests annotated paths. It cannot exclude other splice patterns, non-AUG starts or changes to RNA.
2. Search all bases after UGA in the direction of transcription. Use Rfam RF00031, RF01988, RF01989, RF01990 and RF01991. Use `cmsearch --max --cpu 2 --toponly -T 0`. Compare bit scores to the family thresholds of 35, 70, 63, 38 and 50. A bit score measures agreement with the structural model. Use the [25 known human selenoprotein genes](https://doi.org/10.1074/jbc.M116.756155). Select the longest region following an annotated coding sequence for each gene. Require a complete NM record, a standard start and stop, complete triplets, no unknown bases, a nonempty tail and an internal UGA. Use primary chromosomes. TXNRD3 did not qualify. The controls test recovery of known genes. They cannot establish the detection rate for an unusual RNA. See [input hashes](inputs.csv).
3. Reuse [E059](../initiation/README.md) and [E060](../initiation/audit/README.md). Use calibrated positions from SRR19165065 through SRR19165070. Add the sample and length offset to each fragment beginning. For the first 24 bases, require the read-based held-out frame test. Treated runs 68 and 69 failed that test. Count zero only in calibrated rows. Record excluded reads with beginnings at +110 or later. Use estimated positions +129 through +179 for the first window. The next A triplet overlaps the downstream AUG. Record +180 through +308 separately. Test shifts of three bases either way. Use the remainder after division by three for the frame. The prior screen covered one exon. It cannot link fragments on either side of a junction.
4. Reuse the six [GSE100007 candidate files](../aend/inputs.csv). The original screen required an untrimmed beginning no later than +128 in this alignment. After three extra bases the last possible beginning is +131. The first possible beginning for a site at +129 with an offset of 16 is +113. Check this narrow range with the [same tag and frame controls](../aend/ends.py). Require at least 100 control observations and at least 60% frame agreement. Lowering this to 50% did not rescue a read.
5. Use the [earlier mammal panel](../kozak_mammals/METHODS.md). Require continuous single rows across every alignment block. Check the same chromosome, strand, adjacent coordinates, known bases, aligned endpoints and the previous A hash. Measure animal DNA between the human stop and the end of the first exon. Keep insertions. Count complete triplets before the boundary. Record the first extra stop, starting at one for the first triplet after UGA. A blank means no stop in the available complete triplets. A shift is the difference from 182 bases modulo three. Compare amino acids by position from the beginning of each region. A length change can alter all later matches. This method does not realign proteins. Use one [previously selected assembly](../kozak_mammals/species.csv) per species. Exclude hg38. The Cactus track retained 174 nonhuman assemblies for 170 species. Multiz retained only hg38. The filters favor complete primate alignments. The data do not test the second exon outside humans. [Alignment hashes](alignments.csv) use concatenated MAF block text in response order.

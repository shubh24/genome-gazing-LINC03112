set -eu
# Run from research/replication. Metadata and public inputs remain local.
get_input() {
    if [ ! -s "$1" ]; then
        curl -fsSL --retry 2 "$2" -o "$1.tmp"
        mv "$1.tmp" "$1"
    fi
}
mkdir -p ../../rna-pairs
get_input ../../human.json 'https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chrX;start=2584025;end=2584154'
get_input ../../rna-pairs/locus.json 'https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chrX;start=2567100;end=2609300'
get_input hg19.json 'https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chrX;start=2300000;end=3000000'
get_input hg38Y.json 'https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chrY;start=2583800;end=2584400'
get_input tree.json 'https://api.github.com/repos/gandallab/Dev_Brain_IsoSeq/git/trees/main?recursive=1'
get_input orgtree.json 'https://api.github.com/repos/yalanyang/scIso-seq_organoids/git/trees/main?recursive=1'
for exp in ENCSR676IWT ENCSR257JBF; do
    get_input "$exp.json" "https://www.encodeproject.org/experiments/$exp/?format=json"
done
python3 -m pip install --target ./lib pysam==0.24.1
python3 fetch.py data/cp_vz_0.75_min_7_recovery_talon.gtf.gz data/cp_vz_sc_unified_talon.gtf.gz
python3 cortex.py
curl -fsSL https://raw.githubusercontent.com/yalanyang/scIso-seq_organoids/main/OUTPUT/all.collapse.sorted.filtered.final.gtf.gz -o organoid.gtf.gz
curl -fsSL https://raw.githubusercontent.com/yalanyang/scIso-seq_organoids/main/OUTPUT/all.collapse.sorted_RulesFilter_result_classification.Isoform.FL2.txt.gz -o organoid.tsv.gz
python3 organoid.py
python3 bam.py alignments
python3 read.py alignments > align.log
python3 bam.py "unfiltered alignments"
python3 read.py unfiltered_alignments > unfiltered.log

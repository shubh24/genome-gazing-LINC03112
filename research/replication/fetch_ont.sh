set -eu
for f in annotation.gff raw_counts.csv isoform_classification.txt differential_transcript_usage.csv; do
 curl -fsSL --retry 2 "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE245nnn/GSE245324/suppl/GSE245324_ONT_$f.gz" -o "$f.gz" &
done
wait
curl -fsSL --retry 2 'https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA1027834&result=read_run&fields=run_accession,fastq_bytes,read_count,sample_title,fastq_ftp' -o ong.tsv

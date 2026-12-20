set -eo pipefail
ref=$(python3 -c 'import json;print(json.load(open("region.json"))["dna"].upper().translate(str.maketrans("ACTG","TGAC"))[::-1])')
cc -O3 screen.c -o /tmp/linc-neuron-screen
/tmp/linc-ncbi/bin/vdb-dump "$HOME/Downloads/SRR5680921" -C READ -f tab | /tmp/linc-neuron-screen "$ref" > candidates.tsv 2> status.txt
cat status.txt; wc -l candidates.tsv

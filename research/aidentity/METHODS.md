# Methods for the peptide identity test

## Inputs and reuse

- [E040](../peptide/report.md) supplied A, the 60-residue alternative, the GTEx sequence catalog and the reviewed human UniProt file with isoforms. The [authors’ instructions](https://github.com/ATPs/human_novo_protein_2022) distinguish predicted proteins from entries with peptide evidence. We added the genome map and the relaxed evidence subset from [Zenodo 10417233](https://zenodo.org/records/10417233). These files come from the same study. The subset is not a second sample.
- The [three starts from E056](../synthesis/starts.csv) come from the long RNA atlas and organoid models. We used their coordinates with the earlier [X sequence](../../rna-pairs/fields.py). The X and Y copies match in this interval. The genome scan reuses [E058](../initiation/METHODS.md) GRCh38 DNA. We did not use its ribosome counts.
- [sources.csv](sources.csv) gives the five URLs, file sizes and SHA-256 checksums. We reused three local downloads and retrieved the other two outside Git. These commands download all five files for a new run. Allow 1.5 GB for downloads. The UniProt release can change. The code requires the original checksums.

## Commands

Use Python 3.11 or later, curl and a C++17 compiler on a little-endian computer. Run from this directory. Use only the last command to check the saved results offline.

```sh
set -e
w=$(mktemp -d)
python3 - "$w" <<'PY'
import csv, hashlib, pathlib, subprocess, sys
names = {'reviewed':'human.fasta.gz', 'GTEx':'gtex.gz', 'hg38':'hg38.2bit', 'relaxed':'relaxed.gz', 'map':'loc.gz'}
for row in csv.DictReader(open('sources.csv')):
    p = pathlib.Path(sys.argv[1]) / names[row['source']]
    subprocess.run(['curl','-fLsS',row['url'],'-o',str(p)],check=True)
    with p.open('rb') as f:
        assert hashlib.file_digest(f,'sha256').hexdigest()==row['sha256']
PY
clang++ -std=c++17 -O3 genome.cpp -o "$w/genome"
"$w/genome" targets.txt "$w/hg38.2bit" > genome.csv 2> totals.csv
python3 identity.py "$w" "$w" "$w/hg38.2bit"
python3 check.py
```

## Rules and controls

1. [identity.py](identity.py) extracts only the coordinates for the exact parent identifier from the public GTEx map. Coordinates include both ends and start at one. On the reverse strand, compare the predicted sequence from chrX 2,584,026 through 2,584,208 with both the longer catalog entry and the nested 42 residues of A. Use the first base of A as offset zero. For each earlier RNA model, scan complete groups of three in the A frame after the nearest stop or the beginning of the model. Check ATG and all single-letter differences from ATG. This does not measure actual start use.
2. [targets.txt](targets.txt) includes all three fragments, each pair of adjacent fragments, the full A, a fragment that crosses the A start from upstream, the longer prediction and two controls. The controls use sequences from hemoglobin and histone H4. Trypsin cuts after K or R unless followed by P. Require a protein end or a cut at both ends of a candidate. Permit missed cuts within it. We count catalog records with each match, once per query. Test both exact identity and interchange of isoleucine and leucine, which have the same mass. Keep repeated entries. The relaxed list gives sequence assignments, not direct proof of the entire protein.
3. [genome.cpp](genome.cpp) tests all three reading frames on each strand. It retains soft-masked sequence and splits at unknown bases. It skips stretches with fewer than eight complete triplets. Use the [standard genetic code and vertebrate mitochondrial code](https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi?chapter=tgencodes) for nuclear DNA and chrM respectively. A three-residue filter precedes full verification. No start or cut requirement applies here. [Totals](totals.csv) include 3,049,315,783 unambiguous bases. Entries in genome.csv give one-based inclusive coordinates and the translated neighboring residues. Asterisks denote stops.
4. The hemoglobin sequence matched two regions on chromosome 11. Histone H4 matched 15 exact regions across both strands plus one after I and L exchange. In the reviewed protein records the histone sequence occurs twice but neither match has two trypsin boundaries. The relaxed list contained five hemoglobin sequence matches and no histone control match. These checks distinguish sequence presence from predicted cuts. No search of these sources can determine spectral sensitivity.
5. [check.py](check.py) verifies the summary counts, recalculates the models and fragment boundaries, and checks the reported A matches against the stored reference. Repeat the full commands to search the large files again.

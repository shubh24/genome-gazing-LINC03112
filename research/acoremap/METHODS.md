# E117 · Methods and reproduction

[Results](README.md) · [Plan and additions](PLAN.md) · [Source checksums](sources.csv) · [Hare files](hare_sources.csv)

## Run the checks

Use Python 3.11 or later without optimization. We used Python 3.13.5. Run the following command from this directory without a network connection.

```sh
python3 check.py
```

The check reconstructs the 395 sequences from the reported differences. It verifies each DNA checksum against E073. It recreates the main tables, secondary comparisons and figure in temporary storage. It checks the hare counts, positions and predictions from the saved results. It cannot repeat a genome search without the original genome file.

## Repeat from public DNA

Use curl, Python 3.13, a C++17 compiler and zlib. The Python code uses the standard library. These commands download about 850 MB. They overwrite the E117 results. Run them in a clean copy of this directory in the repository. The public source files can change.

```sh
set -e
w=$(mktemp -d)
python3 ../kozak_mammals/fetch.py "$w"
curl -fsSL --retry 2 'https://hgdownload.soe.ucsc.edu/goldenPath/hg38/multiz470way/hg38.470way.nh' -o "$w/tree470"
python3 source.py "$w"
python3 compare.py
c++ -std=c++17 -O3 hare.cpp -lz -o "$w/hare"
c++ -std=c++17 -O3 protein.cpp -lz -o "$w/protein"
python3 hare.py "$w"
"$w/protein" "$w/test.fa" > "$w/protein_test.tsv"
"$w/protein" "$w/hare.fna.gz" > "$w/protein.tsv"
python3 extras.py "$w"
python3 chart.py
python3 check.py
```

The temporary directory contains the downloads and the two compiled programs. Remove only this directory after the checks. The production run used the same public files. For the genome we checked the [NCBI MD5 record](https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/055/471/105/GCA_055471105.1_ASM5547110v1/md5checksums.txt) and recorded SHA-256. The NCBI species summary can change over time.

## Selection and exclusions

[Source code](source.py) reads the 129 letters at human GRCh38 chrX 2,584,026–2,584,154, reverse strand, including both endpoints and the stop. It extracts the corresponding letters from Cactus 447, Multiz 470, Multiz 100 and Ensembl EPO. For the two UCSC API tracks the hash uses the track array with sorted JSON keys and compact separators. The [E073 method](../kozak_mammals/METHODS.md) defines the species names, synonyms, alignments and coordinates. The assembly selection order was Cactus 447, Multiz 100, EPO and Multiz 470, then the alphabetically first assembly. We preserved these choices.

The [958 source rows](exclusions.csv) include 395 usable records. Of the 563 others, 481 lack the alignment block near A, 29 lack the required start context, 23 have a gap at the start, 16 differ in length, eight have uncertain coordinates, five have unknown DNA letters and one fails the test for an intact sequence. These counts are assembly rows. Many species occur in more than one source. The E073 test required 129 known letters, an ATG, the first stop at 127–129 and ten known letters before A. Missing data can hide real sequences.

[Each row](records.csv) records changes against the human prediction. For example, 19=L in the amino acid column means leucine at position 19. Position 43 in the triplet column is the stop. All rows matched the earlier [DNA checksums](../kozak_mammals/assemblies.csv). Only Saguinus inustus had gaps in aligned columns within A. The ungapped sequence still had 129 bases. Of [49 species with multiple usable records](duplicates.csv), five had differences in DNA and two differed in amino acids. These two were the common marmoset and the dog. The strict comparison removes species with conflicting predicted amino acids and the gapped record.

One record per species gave 334 species. We removed the human reference and the ten other species that E098 had already used. The remaining 323 species include 189 primates. The test keeps previous E073 data for these species. It is independent of the species used to select the 19–37 interval. Related species still share ancestry. The choice of intact records can remove signs of sequence loss or disruption. Comparisons cannot establish the history of a duplicate gene or a causal role for these amino acids.

## Position and ancestry comparisons

[Analysis code](compare.py) uses the standard genetic code. At each site the mismatch fraction is the share of predictions that differ from the human amino acid. The main calculation averages within each genus and then across genera. It gives the same total weight to each genus. The interval fraction averages those values over its sites. A synonymous difference changes a triplet while preserving the predicted amino acid. Each reported difference compares an extant sequence to the human reference. It need not represent a separate mutation.

[Other comparisons](sets.csv) give equal weight to species, distinct DNA sequences or broad source groups. We combine source labels for Cetartiodactyla and Artiodactyla. We treat broad groups as sampling categories. They need not have equivalent taxonomic rank. We also remove each group in turn. One row combines the 23 earlier nonmammal E098 assemblies with three E099 references for a separate check. The [rodent comparison](RODENTS.md) adds the protein predictions from E067 only. It does not add them to the DNA counts.

We used the [Cactus](cactus447.nwk) and [Multiz 470](multiz470.nwk) tree topologies in separate checks. These files keep the branches connecting one assembly per usable species in each panel. At each site we assigned a cost of one to a change and zero to a match. For each possible amino acid at a parent node, we added the lowest costs for its children. The lowest cost at the root gives the [minimum number of changes](trees.csv). Branch lengths and unobserved changes are unknown in this calculation. For example, 20 Multiz 470 records differ at position 4, but three changes suffice on this tree. The samples overlap and the trees need not describe the history of this particular DNA segment.

## Window and helix controls

Positions 2–42 give 23 possible windows of 19. We randomly reassigned the 41 site scores 25,000 times with seed 1172026. We counted the number of permutations where the first window, or the lowest window of all 23, equalled or fell below the observed score at 19–37. The fractions add one to the count and denominator. These comparisons assume exchangeable positions. They cannot account for all neighboring sequence effects, the different chemical properties of the amino acids or an evolutionary process.

For the [helix projection](positions.svg) we used [100 degrees per step](https://www.cambridge.org/core/journals/quarterly-reviews-of-biophysics/article/hiding-in-plain-sight-three-chemically-distinct-helix-types/55EB6C1845791F987565FC5BE93715C4). We took the mean mismatch fraction in the proposed helix and subtracted each site's fraction. We multiplied each difference by a unit vector at that site's angle. We divided the length of the vector sum by the sum of absolute differences. Centering removes a bias from an incomplete final turn. Any side can score. We report zero for the uniform control, where the denominator is zero.

We shuffled site values within each possible helix 25,000 times. The seed is 1172026 plus length and integer angle. We counted results at least as large, allowing a numerical tolerance of 1e−12. The controls use identical values or two contrasting values on opposite sides. The second control had no random order as strong. We also checked 95° and 105° and the longer 11–33 boundary proposed in [E097](../pondaudit/README.md). The [secondary sector check](extras.py) subtracts the largest circular gap from 360°. It enumerates every set of five positions among 19. Without the hare it enumerates sets of three. We chose this additional check after viewing the diagram. The model cannot detect every pattern of binding.

## Hare confirmation

[The DNA scan](hare.cpp) searches both strands in every sequence of GCA_055471105.1. It indexes eight distinct offsets at 15-letter intervals along each 129-letter reference. Matching one full tile selects the same relative offset in a candidate sequence. We use all available tiles from the 2019 hare and human. The screen catches all uninterrupted sequences that differ from either reference at seven or fewer letters. More distant or interrupted copies can escape. Repeated hits at the same genomic position and strand count once. The [analysis script](hare.py) records the number of differences from both references and compares up to 500 neighboring bases per side for candidates with at most 20 differences from either one.

[Controls](hare_controls.csv) include the older hare sequence in both directions, a copy with seven altered tiles, the human sequence in reverse and an empty sequence of unknown letters. All four positive controls returned the expected site. The empty control returned none. The older sequence also matched the 258-letter E073 verification interval. We checked all 312 record names and lengths against NCBI. The 2,752,826,553 bases give 5,505,573,234 oriented 129-base windows. Of these, 107 passed the tile screen and four had at most 20 differences.

[The second search](protein.cpp) translates every frame on both strands without the tile requirement. It excludes any 42-residue window containing a stop or an unknown triplet. It counts windows with an initial methionine and immediate stop separately. It retains every site with at least 32 of 42 amino acids equal to human A, as in [E105](../adeep/METHODS.md). Its coordinates span the 126 coding bases. The DNA scan also includes the three stop letters. The same controls recover both orientations of the old hare prediction and the human prediction. The seven-change control has 27 matches at best and falls below the amino acid threshold. The scan evaluates DNA predictions only.

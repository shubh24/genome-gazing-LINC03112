# E120 · Method and data limits

20 December 2026. [Report](README.md) · [Plan](PLAN.md) · [Calculation](compare.py) · [Offline check](check.py)

## Input and scope

Use [Supplementary Data 1–5](https://static-content.springer.com/esm/art%3A10.1038%2Fs41587-025-02669-x/MediaObjects/41587_2025_2669_MOESM3_ESM.xlsx) of the [rat hippocampus study](https://doi.org/10.1038/s41587-025-02669-x). The [open article](https://pmc.ncbi.nlm.nih.gov/articles/PMC12404177/) describes the acquisition and mass assignment methods. A proteoform is a distinct molecular form of a protein.

- The authors used a reference from rat brain tissue to assign charges. They processed the combined signal from 5,272 single-cell events with the THRASH algorithm. Data 3.1 lists 566 distinct monoisotopic masses. These predict the mass for one specified set of isotopes. The column headings of Data 3.2 and 3.3 give the same numbers. We used the list once. These measurements can still depend on earlier reference and detection steps.
- The authors also made an intact mass search using a list of proteins based on 1,143 mouse hippocampus candidates and rat counterparts. Data 5.3 supplies the rat sequences. Data 5.4 gives 165 theoretical masses and assignments. Data 3.4 has the 165 labels for the first set of cells. The Data 2.1 scores for the other 5,537 cells use the same 165 labels. We verified both sets of labels. Neither score matrix is another list of unidentified masses.
- Data 4 lists 23 experimental masses with additional fragmentation information from tissue. This table and the other tables can overlap. Do not sum the tables or count cells as separate tests of A.
- [MSV000096472](https://massive.ucsd.edu/ProteoSAFe/dataset_files.jsp?task=1414496353314110b391a9356119ad5d) and [MSV000092360](https://massive.ucsd.edu/ProteoSAFe/dataset_files.jsp?task=3440b50ceb9940c28ed90d48393c2439) supply the file listings. We read all 33 and 45 file descriptions. The combined lists include 45 raw files and five DMT data files. The smallest DMT file exceeds 590 MB. Requests for separate sequence files, an annotation table and two DMT headers returned HTTP 429. We used the publisher's workbook. We did not process the DMT files, the raw files or the archived application. No conclusion applies to unreported mass features in the second set of cells.

## Comparison

Use the rat [rn7 sequence](../animalstarts/sequences.csv), chromosome 20, positions 54,423,437–54,423,565 on the forward strand. Positions include the stop. The code verifies the assembly, boundaries, strand, sequence, and count of matches to human A. It reuses the genome comparison from E067. It does not confirm each animal's sequence.

We used [E115](../atwins/twins.py) and [E110](../aformula/formula.py) for element counts and masses. Add water to the residue sum. Check all combinations of an acetyl group on the first amino acid, an oxygen on methionine and a disulfide bond between two cysteines. A disulfide bond removes two hydrogen atoms. The charge calculation adds a proton for each unit of charge. Charges 4 to 9 would put all eight forms inside the instrument range of 500 to 1,500 mass units per charge. This calculation cannot show which charges actually occurred.

The primary comparison uses an absolute difference of at most 10 parts per million of the predicted mass. Repeat at the study's three parts per million. The workbook reports masses to two decimal places or less precision. Calculate the nearest entry in each list independently. After reading the methods we also tested removal of the first methionine, with or without acetylation and the disulfide. This leaves no other methionine. We also allowed an isotope offset of one or two times 1.00335484 Da either way after observing differences near one unit for known proteins. These are secondary checks. The nearest result after isotope adjustment still differs by 28.90 parts per million. We did not apply the paper's instrument calibration a second time to published values.

The [control comparison](controls.csv) applies the same mass rules to the 165 theoretical masses and the 23 measured tissue masses against the 566 features. A match need not represent the same molecule. Different detection and calibration methods prevent this comparison from estimating sensitivity.

## Sequence and mass checks

Data 5.3 alternates headers and sequences. Exclude one embedded title. Keep multiple entries under a single accession. We checked 7,054 entries with 5,812 different accession labels. Search each different sequence for the complete chain and each of its 35 windows of eight amino acids. Repeat with isoleucine and leucine treated as interchangeable because they have the same mass.

For each of the 165 named forms, consider all library sequences with that accession. Remove the initial methionine only when the label specifies removal. Add an acetyl group if indicated. Select the closest theoretical mass within this accession. Allow 0.0051 Da for rounding. This is a consistency check of the library and labels. It cannot validate a biological identification.

We matched 80 of 82 forms without acetylation and 82 of 83 with it. Three labels for Q9R063-1 gave discrepancies near 72.02 Da. We could not resolve them. Exclude these three from the reconstructed comparison. See the [calculation counts](calculation.csv) and [discrepancies](discrepancies.csv). For each distinct chain of at least 19 residues with standard amino acids, use the maximum mean Kyte–Doolittle score across all 19-residue windows as in [E090](../aintact/review.py). Exclude chains with the letter U from this score only. The rat query gives 3.28421. The largest among the 153 reconstructed chains is 2.47368.

## Reproduction

Use Python 3.11 or later and curl. Run `python3 check.py` here for offline checks. Full recalculation replaces the local tables. Run the commands below in a separate checkout. The [source register](sources.csv) gives the SHA-256 for the workbook. For each live index we hash the sorted list of filename and size pairs in compact JSON. This excludes changing access dates.

```sh
w=$(mktemp -d)
curl -fsSL 'https://static-content.springer.com/esm/art%3A10.1038%2Fs41587-025-02669-x/MediaObjects/41587_2025_2669_MOESM3_ESM.xlsx' -o "$w/official.xlsx"
curl -fsSL 'https://massive.ucsd.edu/ProteoSAFe/dataset_files.jsp?task=1414496353314110b391a9356119ad5d' -o "$w/m1"
curl -fsSL 'https://massive.ucsd.edu/ProteoSAFe/dataset_files.jsp?task=3440b50ceb9940c28ed90d48393c2439' -o "$w/m2"
python3 compare.py "$w"
python3 check.py
```

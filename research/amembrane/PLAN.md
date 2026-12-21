# Can human brain membrane data test A?

20 December 2026. Exploratory screen. We know the negative results of E040 to E047 and the predicted membrane anchor in E004. We chose PXD027456 and PXD014376 for brain fractions and the availability of public results. We will try PXD027456 first because it includes the soluble fraction.

1. Confirm the published fraction definitions and search library. Record available files and technical exclusions. Look for a peptide list. If necessary check whether we can read individual spectra.
2. Test reported peptide sequences against the 42 human residues. Treat isoleucine and leucine as equal. Search whole observed fragments of at least seven residues. Mark tryptic products, exact spelling and competing protein assignments separately. Ask whether the database could include A. A missing assignment cannot exclude a peptide outside the search database.
3. Test reported recovery of known small membrane proteins. Prioritize ATP synthase, cytochrome oxidase and ubiquinol-cytochrome reductase subunits. Compare the membrane fractions with the final soluble fraction if possible. Check for soluble controls. These checks do not establish sensitivity to A.
4. A possible signal needs unique evidence and inspection of actual spectra before any positive interpretation. An assignment does not prove release of A. Use published data only. Do not treat pulse, cell or donor counts as independent if the design uses multiple fractions per brain.

## Control decision before reading the results

The parameter file reports reviewed human UniProt as the search reference and seven measured fractions per brain. Use all current reviewed human entries up to 100 amino acids with a UniProt transmembrane feature. Split at 42 and 60. Check the ATP synthase, ubiquinol-cytochrome reductase and cytochrome oxidase subunits within this group as positive controls. Use GAPDH and LDHA as high abundance soluble comparisons. Score observed sequence matches with protein-specific assignments. Separate direct sequence evidence from matching between runs. The control group includes proteins with unknown abundance in the particular brain samples. Report counts, not an estimate of the probability of detecting A.

## Additional check after counting controls

Among membrane proteins identified by a unique sequence, how often does a single assigned peptide include a membrane segment? Check any overlap, at least 19 amino acids inside the segment (the width used in E004) and a complete annotated span. The 19-residue test measures how often we see a long part of the segment. It does not require every segment to be that long.

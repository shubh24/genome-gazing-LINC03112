# Did the Cao study detect A or B?

**No matching peptide was found. The study had limited ability to test the proposed products.**

I searched all 170,529 distinct novel peptides in the [Cao study](https://pmc.ncbi.nlm.nih.gov/articles/PMC10867589/). This includes 154,258 from table S4, 11,992 with multiple locations and 4,279 other peptides. I treated isoleucine and leucine as equivalent. No reported sequence was a contiguous part of A or B. None of the 138,831 predictions in table S5 included the complete A or B sequence. This check used reported identifications. It did not reprocess raw spectra.

## Did the search include our predictions?

The [source database](https://zenodo.org/records/10417233) contains 2,753,535 GTEx protein predictions. Only one includes A. Entry ALL_29834935.p2 has 18 additional amino acids before A. None includes full B. The authors state that their prediction method excludes overlapping reading frames. This limits any comparison of A and B. A database prediction is not a measured peptide.

I calculated the fragments that result when trypsin cuts at each standard site. The study required 9 to 40 amino acids for novel peptides. It also allowed up to two missed cuts.

| Fragment | Length | Matching reviewed human sequences | Limitation |
|---|---:|---:|---|
| A start | 10 | 0 | The longer prediction gives a different first fragment. |
| A middle | 24 | 0 | This fragment meets the length rule. Its high fat solubility can make detection difficult. |
| A end | 8 | 0 | Below the minimum length alone. |
| B start | 2 | 16,469 | Too short and common. |
| B end | 3 | 3,914 | Too short and common. |

Three internal B fragments have 9, 9 and 22 amino acids. None occurs in the 42,545 reviewed human sequences checked. Reference absence does not guarantee a unique source across unannotated products. Larger fragments can occur if trypsin misses a cut. A shared internal fragment cannot establish the exact starting point or the release of a complete peptide.

A useful follow-up is a search of public neural spectra that can distinguish the predicted start of A from the longer product. Include the predicted B sequence and controls for similar short membrane proteins. A result needs spectrum-level checks and independent confirmation.

## Reproduce

Run `python3 evidence.py` and `python3 evidence.py gtex` in this directory. The predictions come from ../evolution/frames.csv. The local files findings.txt, count.txt and coverage.tsv contain the results. The program checks the Zenodo downloads against the recorded sizes and MD5 checksums in zen.json. The auxiliary 2022 multiple-location table is a separate historical check. It is excluded from the final 170,529 count.

Sources include the [authors' file guide](https://github.com/ATPs/human_novo_protein_2022), [Zenodo record](https://zenodo.org/records/10417233) and [UniProt reviewed human proteins with isoforms](https://rest.uniprot.org/uniprotkb/stream?format=fasta&compressed=true&query=proteome%3AUP000005640%20AND%20reviewed%3Atrue&includeIsoform=true).

Run `python3 restore.py` before the analysis to download the source inputs. Use Python 3.11 or later. UniProt can change. The script checks the original checksum and warns if the reference changed.

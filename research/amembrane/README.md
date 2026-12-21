# Could a human brain membrane study detect A?

20 December 2026. The answer remains open. [PXD027456](https://www.ebi.ac.uk/pride/archive/projects/PXD027456) recorded proteins from ten human brains. **No reported peptide matched A among 42,108 usable rows.** The search library is the main limit. It used reviewed human proteins. The current version of that library lacks A and each of the three expected pieces. A search of the original measurements with A added could give a different result.

We checked a separate set of public data from those in [E042](../../experiments/E042.md) and [E046](../../experiments/E046.md). We searched published identifications. We did not reprocess the original mass spectra or test the activity of a protein.

## What did the study recover?

[The researchers](https://doi.org/10.1093/braincomms/fcac103) separated each brain sample into six pellets and a final liquid. Pellets contain structures from the cell, including membranes. The liquid represents the soluble contents of the cell. We counted proteins with a peptide that the study identified directly by fragmentation and that matched only one protein in our reference. We excluded matches transferred from a different run.

| Length of the reference protein | Reviewed membrane proteins | Found in at least one pellet | Found in the final liquid |
|---|---:|---:|---:|
| 1 to 42 amino acids | 5 | 0 | 0 |
| 43 to 60 | 25 | 5 | 0 |
| 61 to 100 | 119 | 22 | 1 |
| All three groups | 149 | 27 | 1 |

These groups contain all reviewed human proteins of this size with a recorded membrane span in our reference. We do not know which were present in these brains. The ratio 27 of 149 cannot estimate the chance of detecting A. Six pellets give more opportunities to see a peptide than one liquid fraction. The counts do not measure enrichment.

- Nineteen of the 27 had at least two different unique peptides. The shortest reference with a unique peptide was TOMM7 at 55 amino acids. The prediction for A has 42.
- Eleven of 15 selected subunits of energy production complexes had a unique peptide. A unique UQCR11 peptide occurred in pellets from nine brains and in none of the ten soluble fractions. Both soluble comparison proteins, GAPDH and LDHA, appeared in all ten soluble fractions and in pellets.
- A separate [membrane study](https://doi.org/10.3390/proteomes7030030) listed gene symbols matching 15 of 149 controls. Its public workbook gave protein totals. We could not search peptide sequences in that table.

## Can this method see a membrane segment?

The middle piece of A includes the 19 amino acids proposed to hold it in a membrane in [E004](../../experiments/E004.md). After reviewing the controls, we asked where their identified peptides fall. Of the 27 proteins with a unique match, 18 had a unique peptide that touched an annotated membrane span. Eight had a single peptide extending at least 19 residues into such a span. Seven had a single peptide covering an entire annotated span. The criteria overlap. Some spans have fewer than 19 amino acids.

The measurements can recover some long membrane segments. The best next test would compare actual spectra against A, short control proteins, alternative human sequences and negative controls. No conclusion about the release, location or function of A follows from these tables.

[Plan](PLAN.md) · [Methods](METHODS.md) · [Counts](counts.csv) · [Controls](controls.csv) · [Membrane spans](span.csv) · [Sources and checksums](sources.csv)

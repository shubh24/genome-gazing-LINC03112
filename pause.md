# LINC03112 and ribosome pauses

The rat data contain a candidate pause. The human data checked here cannot resolve it.

## Rat neurons

[Anthropic, Figure 2 and supporting text](https://conjectures.claude.com/genome-gazing/25) report 86 of 217 footprints at one position in codon 35. This is 39.6% overall and 44.6% of the 193 footprints in codons 27 to 41. The latter window has 15 codons. Even if all 107 remaining footprints in that window fall outside codon 35, the peak is 11.25 times the average of the other 14 codons. That ratio describes the concentration of reads. It does not measure time or statistical significance. The region has uneven coverage. The report gives no breakdown of the peak by sample. I did not recount raw rat reads.

The human cell line comparison in the same report used codons 2 to 34. The published figure has no equivalent human measurement at 35.

## Human check

I selected two stem cell and two retinal pigment epithelial cell studies from [GWIPS](https://gwips.ucc.ie/downloads/). These cell lines cannot represent all human neurons. I checked the human GRCh38 X and Y copies in processed elongating ribosome A-site tracks. All four lack measurements across the candidate. They also have no intervals in the first 2,781,479 bases of X. They have 200 to 515 intervals each in an equal length region starting at zero-based position 3,000,000. Reads from shared X and Y sequence can be difficult to assign. These tracks cannot establish the cause of the gap.

The CSV contains one row per codon per chromosome and study. Blank values indicate missing measurements. Codon 43 is the stop. The text log lists nonzero codons and counts of recorded intervals for larger comparison regions. Intervals are not read counts.

Run pause.py with Python, numpy and pyBigWig after placing each BigWig in /tmp/linc-TABLE.bw. Replace TABLE with the table name from the CSV. The URL is https://gwips.ucc.ie/downloads/download.php?tableName=TABLE&assemblyName=hg38

## Interpretation

Check whether the rat peak recurs in separate samples, whether the ribosome positions are assigned consistently, and whether the peak persists after correction for [measurement bias](https://pubmed.ncbi.nlm.nih.gov/36865295/). A pause can coexist with release of a functional peptide. A separate causal claim is that the pause controls another process. It needs evidence of that effect.

# Can we detect fragments in the SERCA2 experiment?

**We detected two pump sequences. We could not identify a LINC03112 or TUNAR fragment.** These samples are not known to contain either small protein. They cannot establish whether the method can detect either protein when it is present.

## What we tested

The [Hein study](https://pubmed.ncbi.nlm.nih.gov/26496610/) collected tagged proteins and material associated with them from human HeLa cells. The [sample table](https://ftp.pride.ebi.ac.uk/pride/data/archive/2015/10/PXD002815/PXD002815_community_annotated.sdrf.tsv) labels series MCP_ky_0003919 as ATP2A2. The tag entry LAP-O55143 refers to [mouse SERCA2](https://www.uniprot.org/uniprotkb/O55143/entry). These are three measurement files from the same project, not three human donors.

We repeated the earlier LINC03112 search and added [human TUNAR](https://www.uniprot.org/uniprotkb/A0A1B0GTB2/entry). We retrieved the index and selected measurements from [PXD002815](https://proteomecentral.proteomexchange.org/ui?pxid=PXD002815). A spectrum records the masses and intensities of fragments. We screened 44,485 spectra for a compatible starting mass. We read the individual fragment peaks for 173 spectra. The new test uses the same three files as the earlier search. It is not independent replication.

| Search | Selected spectra | Initial pattern passed | Also passed the shuffle test | Also beat alternatives |
|---|---:|---:|---:|---:|
| LINC03112 frame A | 91 | 2 | 1 | 0 |
| TUNAR | 70 | 0 | 0 | 0 |
| Selected pump controls | 12 | 2 | 2 | 2 |

The pump controls were selected for close starting masses. They were not randomly selected. These counts cannot measure the probability of detecting a rare peptide.

## What did the checks show?

- File 2, scan 8341, was the strongest LINC03112 candidate. It scored 1.09776. A different sequence in the human reference, SSDKLNLVTK, scored 1.10837. Narrowing the fragment tolerance from 0.50 to 0.30 daltons reduced the number of supported cuts from six to five. This candidate failed both checks. We cannot assign the spectrum to either sequence with confidence.
- All 91 mass candidates were for MQSLISPVTK, the start of the proposed product. None matched AILVALFIFAILLILYVILWYICR or DVDCDHGI. We also checked MVITSENDEDR and VITSENDEDR from TUNAR, with and without the first methionine. None matched the long TUNAR fragment EESVLAMLGIIGTILNLIVIIFVYIYTTL by mass. The short fragments GGQEK and ESK cannot meet our minimum of five supported cuts.
- File 2, scans 7602 and 15348, supported the pump sequences EWGSGSDTLR and EFTLEFSR under both rules. In the reviewed human reference the first occurs in SERCA2. The second occurs in several pump proteins. These shared sequences cannot establish which species supplied the signal.
- A [separate RNA comparison](context.md) found no measurable TUNAR RNA and no signal over the 129 letters in 12 HeLa libraries. These were different cultures. We found measurable RNA for both genes during neural development. The [human brain search](../brainserca/METHODS.md) and the [TUNAR tests](../tunar/README.md) address separate questions.

## How we searched

1. [read.py](read.py) uses the scan index, scan event and parameter offsets for these three Thermo RAW files. We consulted [OpenTFRaw](https://github.com/Sigilweaver/OpenTFRaw) for the file layout. The reader checks the index lengths, event boundaries and highest peak in each selected spectrum. It uses the recorded charge where available. The mass screen tests charges 1 to 5, a mass to charge ratio between 200 and 2200, and zero to two additional isotope units. We used a 20 parts per million limit. We allowed oxidation of methionine, a 57.021464 dalton modification on cysteine and acetylation at the tested starts.
2. We tested 15 candidate pump fragments. For these controls we required a recorded charge, no isotope correction and an error below eight parts per million. We selected the four closest matches per file. This check tests whether strong signals can survive the scoring rules.
3. [score.py](score.py) compares the strongest 50 peaks with predicted b and y ions. These ions come from cuts along the peptide. It tests charge one and, for a starting charge of at least three, charge two. Each measured peak counts once. The score adds the fraction of supported cuts and the fraction of the intensity explained. We required at least five cuts, at least 60% of possible cuts and at least 15% of the peak intensity.
4. We used 499 random rearrangements of the residue masses with the final residue fixed. We counted scores at least as high and added one to the count. We divided by 500 and required a result at most 0.01. This test does not estimate the error rate across the study.
5. We compared compatible fragments from 42,545 reviewed human protein sequences including variants. We allowed 6 to 30 residues, up to two missed trypsin cuts, fixed cysteine modification and up to one oxidized methionine. The earlier check stopped at 23 residues. We extended this range to include the long target fragments. We exclude the tested sequence and sequences that differ only by leucine or isoleucine from the competing set. A result must score higher than every remaining candidate. The reference lacks many possible sequences and modifications. We did not search all mouse proteins.
6. See the [original tolerance results](scores.csv), [stricter check](strict.csv) and [source files](files.csv). The checksums cover concatenated blocks in sorted filename order. These are partial downloads. After full transfers proved slow, we used byte ranges. We resumed failed connections from the saved blocks. The analysis excludes no selected spectrum.

## Repeat the analysis

Use Python 3.11 or later and curl. Run in this directory. Keep the temporary directory outside Git. The reference archive SHA-256 was `4d15a4f2c5ed0eba1fa20b82ed4dcbcb7891510ff22bb874cbf51204311e1ece`. The public reference can change. See [RNA methods](context.md#repeat-the-analysis) for the other data.

```sh
d=$(mktemp -d)
python3 ../peptide/restore.py --reference-only
python3 read.py "$d"
python3 score.py "$d" ../peptide/human.fasta.gz .50
python3 score.py "$d" ../peptide/human.fasta.gz .30
python3 draw.py
```

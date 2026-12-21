# Reproduce the mixed spectrum test

20 December 2026 · [Question and prediction](PLAN.md) · [Results](README.md)

## Measurements

The [public brain study](https://doi.org/10.1093/braincomms/fcac103) separated tissue from ten human brains into six pellets and a liquid. The 70 runs come from the same material as [E085](../amembrane/README.md) and [E102](../afractions/README.md). Each spectrum records fragments from ions that the instrument selected together. More than one molecule can contribute to a spectrum. We used these data to test sequence evidence. We made no comparison between people.

Use the Python standard library. We used Python 3.14 on macOS. Complete the [E111 download](../aactin/METHODS.md) from [PXD027456](https://www.ebi.ac.uk/pride/archive/projects/PXD027456). Keep its temporary directory with `jobs.json` and the 82 available PRIDE responses under `proxi/`. The E111 inputs already contain the selection. No additional download is necessary. Set `work` to this directory. From this folder run

```sh
python3 -B evaluate.py "$work"
python3 -B check.py
```

Only the second command works without the files. The first command replaces the tables. It does not edit the input files. We reuse the atomic masses and formula functions in [E110](../aformula/formula.py). The list of jobs contains 299 distinct scans within five parts per million of E102 form 18. We stopped retrieval early. The script uses only the 82 spectra in the [saved selection](../aactin/spectra.csv). Form 18 consists of the first ten amino acids of A with an acetyl group on the first amino acid and an oxygen atom on methionine. [Input check](inputs.csv) records a SHA-256 digest of the concatenated binary SHA-256 digests of the response bytes in selection order. A change in server formatting can change it. E111 retains the individual file checks.

[Coverage](coverage.csv) counts all spectra with the correct public identifier, readable status and matching lengths of mass and intensity lists. We retained finite positive peaks. We used the charge z from the study table. We also computed the mass of the selected ion from the PRIDE record, assuming that charge. We divided the difference between this mass and the study mass by z after a possible correction of up to two isotope steps in either direction. One step is 1.00335484 Da. The strict subset requires a difference of at most 0.025 mass units per charge and the same recorded charge. The other set includes every spectrum. The two sets overlap.

## Evidence for each peptide

For a given peptide, we calculated the mass of each fragment extending from its beginning (b) or end (y). In the main search we used singly charged fragments. A charge of one also remained eligible when the initial peptide carried only one charge. We checked for competitors with any charge from one to z. We repeated the test for fragments of the target itself with any charge from one to z. We checked the 100 strongest positive peaks in both cases. One further check used all positive peaks and all charges up to z.

We calculated [possible overlaps](masks.csv) with both other peptides in each test. For example, to check A we excluded every b or y ion that the actin fragment or ELLAVPDNYK could also explain. The comparison included their full mass and their b, y and a ions. An a ion has the mass of the corresponding b ion minus carbon monoxide. We included loss of water or ammonia and zero, one or two isotope steps for each alternative. When A was a competitor we also included loss of CH3SOH from ions with the modified methionine. We did not combine multiple neutral losses. We excluded a target ion if its 20 parts per million mass window overlapped any such window. This removes a source of ambiguity even when an observed mass falls in only one of those two windows. We did not test all possible fragments or other proteins.

The search chooses the strongest peak within 20 parts per million of each remaining predicted ion. It counts a peak once and a cut position once. Two different charges from the same cut cannot give two cuts. A screen flag requires at least three cut sites, both b and y ions, and at least one match at 1% or more of the original strongest peak. This rule tests weak signals. It cannot establish a peptide identity. [Result table](residuals.csv) ranks first by the number of distinct cuts, then by the fraction of selected intensity from matching peaks. It reports the strongest single matching peak separately. [Counts by charge](cut_counts.csv) retain the distribution of cut counts. [Ion counts](ions.csv) give frequencies for individual ions. [Joint counts](joint.csv) show how often the evidence for multiple peptides occurred together.

## Separate oxygen loss check

Oxidized methionine can lose CH3SOH during fragmentation. This loss can depend on the charge and sequence of the ion. See [Reid and colleagues](https://pubmed.ncbi.nlm.nih.gov/15359728/) and [examples with sequence ions](https://pmc.ncbi.nlm.nih.gov/articles/PMC2820399/). We subtracted 63.998286 Da from the neutral mass of each A b ion. Only b ions contain the oxidized methionine in this sequence. We applied the same competitor mask. We counted spectra with at least two separate b ions carrying this loss. We also checked whether a direct b peak and its loss peak occurred together. The full precursor loss uses the same charge as the selected ion. It applies equally to every shuffle, so it cannot identify A. None of these losses count toward a primary flag.

## Chance matches

We shuffled the eight internal residues of A and kept its ends and both chemical changes. The first residue is methionine. The last is lysine. We rejected duplicates after treating isoleucine and leucine as equal. The random generator uses a fixed seed. Each of [499 shuffles](shuffles.csv) goes through the full primary test and the all-peak test using the same spectra. We applied the same charge and overlap rules. Every shuffle preserves some masses, including those of b1 and y9. Some stronger or weaker spectra can dominate many shuffles.

The [comparison table](comparison.csv) compares the best A result across a set of spectra against the best result for each shuffle across the same set. It also compares flag counts, summed cuts, spectra with at least two cuts and the highest frequency of a cut. The last column adds one to both the exceedance count and the number of shuffles. A second comparison keeps only shuffles with the same number of eligible ions at initial charge two. These descriptive comparisons do not estimate a false discovery rate across the study. Repeated spectra do not represent independent people.

## Computer controls

1. [Added signals](added.csv) use eight selected A ions with eight different cuts and fixed small mass offsets [listed here](spikes.csv). We added the peaks to the original spectra before selecting the strongest 100. We changed the height of the strongest new peak from zero to 20% of the strongest original peak. The other seven new peaks scale with it. No physical process determined these relative intensities.
2. [Pairs of control spectra](blend.csv) use every pair of strict charge two records assigned to actin and ELLAVPDNYK. We scaled each spectrum to its strongest peak. We reduced one by a factor of 50, 10 or 2. We pooled the peak lists and selected the strongest 100. We reversed which peptide supplied the stronger signal. We did not merge neighboring peaks or simulate instrument noise. We tested the two known sequences and A independently. The many pairs reuse the same spectra.

These controls test the software. They omit sample preparation, the chemical behavior of A and the way the instrument selects molecules. They cannot give a detection limit for A in human tissue.

## Additional competitors

After [E115](../atwins/PLAN.md) reported other proteins with similar masses, we added a [specificity check](specificity.py). Take the distinct eligible sequences for A_AcOx in the study condition in [the reference table](../atwins/candidates.csv). The digestion allows two missed cuts and uses carbamidomethyl protection on cysteine. We reused the E115 mass constants. First include the ten exact molecular formula matches and ELLAVPDNYK. Then include all 85 candidates within five parts per million of the modified A mass. Apply the same conservative mask, including cross-charge overlaps, losses and isotope peaks. [Theoretical ions](specific_ions.csv) show which singly charged A ions remain. [Observed counts](specific_counts.csv) give the results in these larger masks. These calculations do not assume that any of the additional proteins were present. Masking all of their possible fragments at once can remove too many ions for the screen to work.

## Follow-up on timing and the repeated loss signal

[The timing comparison](../aretention/times.csv) gave six unassigned scans before minute 170 that lay outside both time groups. [The follow-up](followup.py) uses the same scoring rules on the five available records. We also checked an isolated signal from break eight after loss of CH3SOH. Its predicted mass matches the last eight amino acids of VDPGFEGVTLK in [the comparison set](../atwins/candidates.csv). For this alternative we excluded that shared signal and any fragments that the original two competitors could explain. We counted the remaining distinct breaks in the 100 strongest peaks. This extra comparison followed inspection of the observed loss peaks.

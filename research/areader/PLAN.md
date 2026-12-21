# Second search of the same measurements

20 December 2026. We inspected the search settings, E085 controls, file sizes and the first instrument filter. We now know the initial targeted results. We have not yet searched these data with Sage. The check reuses measurements from targeted searches and adds no new biological samples.

Can a general protein search program distinguish the three standard fragments of A when A competes against reviewed human proteins? Would it recover other small membrane proteins in the same data?

- Search six PXD035950 NGN2 raw files together. If we recover a matched adult brain pellet and liquid from PXD027456, search that pair separately. Use only MS2 spectra. Check the instrument and estimate error rates within each search.
- Use all reviewed primary proteins from E085. Add the proposed human A and B sequences and the longer entry from E083. Include the three trypsin products and allow for two missed cuts. Generate reversed peptides for comparison. Use a 20 parts per million precursor window. Use 0.5 dalton for ion trap fragments or 20 parts per million for high resolution fragments.
- Look for a first place match with both spectrum and peptide q values at most 0.01. Check whether the same piece occurs in multiple runs and whether it occurs in any other reference sequence. Check predicted B separately. Record low quality first place calls, if any. Inspect any candidate before interpreting it.
- Check the E085 small membrane group, including TOMM7 and TUNAR. Count proteins with peptide support unique to a single entry, including a check for isoleucine and leucine with identical mass. Compare short proteins up to 42 and up to 60 residues. Fragment evidence cannot establish release of the whole chain.

## Cysteine check

While the first search was running, the targeted test found stronger evidence for a control fragment containing unmodified cysteine. We added a second search of the same six files with no fixed addition to cysteine. Compare accepted spectra for peptides with cysteine and the same MIF fragment LLCGLLAER. Keep the two searches separate. This does not establish how every cysteine in these samples behaved.

## After the first Sage result

With protected cysteine, four of 30 membrane proteins of at most 60 amino acids had a unique hit. We then asked how often any accepted segment was as water-repelling as the middle of A, using the E004 maximum score in a window of 19 residues. Count distinct unmodified peptide sequences as written in the database. Isoleucine and leucine contribute different scores but have equal mass. Report a bound with both assigned the score of isoleucine and compare to A with both assigned the score of leucine.

## Gel chemistry

The first search retained only seven spectra containing cysteine. Removing the fixed addition gave eleven. A further exploratory search substitutes a mass of +71.037114 per cysteine. Acrylamide from a gel can cause this change. The authors used an in-gel digest. This does not establish that the change occurred. Use the same six files, search controls and filters. If it explains a widespread difference, expect many more accepted peptides containing cysteine and little change for other peptides. Count the A matches regardless of the result.

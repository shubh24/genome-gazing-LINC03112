# LINC03112 · What do 129 DNA letters do?

**Evolution has preserved much of a short protein sequence. We still do not know whether human cells release the complete chain or what it does.**

[Start here](START_HERE.md) · [Research map](MAP.md) · [Hypotheses](hypotheses/README.md) · [Experiments](experiments/README.md) · [For AI agents](AGENTS.md)

This is an independent investigation of [Genome Gazing conjecture 25](https://conjectures.claude.com/genome-gazing/25). We analysed public data and ran computer simulations. We did no laboratory experiments. The results are exploratory and have not had independent peer review.

## Do human neurons make the peptide?

The 129 DNA letters contain a possible recipe for a peptide, a chain of 42 amino acids. We call this recipe **A**. We can test for the chain by measuring its mass and the masses of its pieces. The pattern of these measurements is called a spectrum.

**We found no convincing match to the complete chain.** In [90,564 spectra from two human neuron cultures](experiments/E103.md), seven measurements matched a possible mass of A. None had enough matching pieces. The test detected 60 of 61 spectra assigned to other chains of the same length. None of the reported chains had a section as water-repelling as the middle of A. The preparation could miss a peptide like A.

An [earlier search of 2,059,870 human brain spectra](experiments/E091.md) also found no convincing match. That search [missed many known controls](experiments/E092.md). [Identifying a complete chain](hypotheses/H032.md) and [finding its function](hypotheses/H003.md) remain separate questions.

| What else did we check? | Evidence |
|---|---|
| Could we detect pieces of A after an enzyme cut the proteins? | No piece passed in [324,394 spectra from cultured neurons and cortex](experiments/E101.md). [A second search](experiments/E107.md) reused six neuron files and missed all five membrane controls up to 42 amino acids. |
| Could actin hide a piece of A? | A piece of actin and one modified form of the first ten amino acids of A have [the same chemical formula](experiments/E110.md). No spectrum passed for this piece of A in the [82 brain](experiments/E111.md) or [66 motor neuron](experiments/E113.md) spectra checked. [Mixture controls](experiments/E112.md) often missed weak signals. We stopped retrieval early and put this search [on hold](hypotheses/H040.md). |
| Could a ribosome read past the stop signal? | [Three RNA models](experiments/E104.md) could specify 133 amino acids if this happens. The ribosome data do not establish it. |
| Could A affect calcium pumps? | RNA for [three pump genes](experiments/E108.md) rose with RNA over A in all 12 donors. Many other genes showed the same change. This cannot identify a partner. A [simulation control](experiments/E051.md) failed to recover a known interaction. |

## Do fish ribosomes read A?

In [one day 5 zebrafish sample](research/afishreading/README.md), two positions in the last group of three letters carried **17 of 29 signal units** on chromosome 1. The pattern resembles signals at the ends of known genes. We chose this comparison after seeing the signals. Neither copy passed our planned test for reading the whole sequence.

An earlier start could give **102 amino acids with the same last 42**. Both predictions have the same stop. We cannot tell which start the cell used. At 48 hours, [a separate study](research/afishreading/g11.md) showed signal at only one position. The samples contain whole animals.

[![The 42- and 102-amino-acid predictions share the same stop.](research/afishreading/end_signal.svg)](experiments/E116.md)

## Which parts of A have stayed the same?

In [322 of 323 mammal species](research/acoremap/README.md), the predicted amino acids at positions 19–37 match human A. The DNA differed in 249 of these matches. Adding [mouse and rat](research/acoremap/RODENTS.md) gives 323 matches in 325 species. Several nearby sections are at least as well preserved. There is no clear preference for one side of the predicted membrane helix.

The [blonde ray](experiments/E099.md) matches all 42 predicted human amino acids. Two sharks each match 41. [Pond](experiments/E097.md) proposed a role for cysteines 33 and 38 and histidine 40. All [38 earlier references](experiments/E098.md) matched these positions.

[Sea lamprey and Atlantic hagfish](experiments/E105.md) have three strong DNA matches to A. All three preserve positions 19 through 37. At position 38, all have tyrosine where humans have cysteine. This difference is called **C38Y**. It weakens the idea that [all relatives of A need the same three amino acids](hypotheses/H038.md). A role specific to jawed vertebrates remains possible. Human [zinc binding](hypotheses/H033.md) remains open. The [search for a chain with a bond between the two cysteines](experiments/E109.md) lacked a verified control with this bond.

## What changed as cells became neurons?

In one study, one RNA version contained the 129 letters and a second left them out. The share of reads assigned to the first version rose as the cells developed.

[![The share of reads assigned to the version containing the 129 letters rose from 3.25% in stem cells to 10.81% at an intermediate stage and 79.33% in cortical neurons. Three cell stocks came from one donor.](visuals/rna-share.svg)](experiments/E011.md)

**The large change comes from one donor.** In [12 other donors](experiments/E014.md), neurons had more RNA over the 129 letters. They also had more RNA over the part that both versions share. Those short reads cannot tell us how much the share of complete versions changed. [See the replication tests](research/replication_summary.md).

[RNA start signals](experiments/E054.md) changed in one of four cell lines. The other lines had too little signal. A ribosome can also begin a different recipe, **B**, 106 letters before A. [Human neuron data](experiments/E058.md) show a signal near B. We cannot tell [how often cells finish either recipe](experiments/E059.md). Many [monkeys share both human start sequences](experiments/E078.md).

## Explore the investigation

| I want to… | Start with |
|---|---|
| Understand the science without specialist training | [Five-minute guide](START_HERE.md) · [Glossary](docs/GLOSSARY.md) |
| See the full range of work | [Map of questions and experiments](MAP.md) · [Key findings](DISCOVERIES.md) |
| Challenge an interpretation | [Hypotheses and alternatives](hypotheses/README.md) · [Tests that did not settle the question](docs/NEGATIVE_RESULTS.md) · [Limits](docs/LIMITATIONS.md) |
| Trace a result to a study | [Source index](docs/REFERENCES.md) · [Technical overview](RESEARCH.md) · [Reproduction instructions](docs/REPRODUCE.md) |
| Follow how our conclusions changed | [Timeline](docs/TIMELINE.md) · [Research log](docs/LOG.md) |
| Contribute a test or use an agent | [Open questions](ROADMAP.md) · [Machine-readable evidence](evidence/README.md) · [Contribution guide](AGENTS.md) |

## Check the record

Run these commands from the repository root with Python 3.11 or later. They use the saved tables and require no downloads.

```sh
python3 scripts/check.py
python3 scripts/guide.py --show H001
```

The first command checks the saved results and guide. The second returns the RNA version hypothesis and its evidence as JSON. Repeating the original data processing can require large downloads and additional software. See [how to reproduce the analyses](docs/REPRODUCE.md).

For citations, use [CITATION.cff](CITATION.cff), identify the commit and analysis ID, and cite the original study. The [source index](docs/REFERENCES.md) links to the studies through their reports.

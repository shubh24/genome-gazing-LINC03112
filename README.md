# LINC03112 · What do 129 DNA letters do?

**Evolution has preserved the instructions for a tiny protein. We still do not know whether human cells release it or what it does.**

[Start here](START_HERE.md) · [Research map](MAP.md) · [Hypotheses](hypotheses/README.md) · [Experiments](experiments/README.md) · [For AI agents](AGENTS.md)

This is an independent investigation of [Genome Gazing conjecture 25](https://conjectures.claude.com/genome-gazing/25). We analysed public data and ran computer simulations. We did no laboratory experiments. The results are exploratory and have not had independent peer review.

## Do human brain cells make the complete peptide?

The 129 letters could specify a peptide, a short chain of 42 amino acids. We call this proposed recipe **A**. If the ribosome finishes reading A, it can release the chain inside the cell.

**We found no convincing match for the complete chain.** We searched [2,059,870 mass spectra from 204 processed human brain files](research/aprotein/README.md). Each spectrum records a pattern of peaks. The mass matched the prediction for A in 100 spectra. None had enough matching fragments to identify A.

The same rule [missed most individual spectra assigned to two known peptides](research/aprotein/CONTROL.md). We cannot rule out A. Our next priority is to search measurements from developing human neurons. We will include A in the search list and check that the method can detect other short membrane proteins in those samples. [Detecting A](hypotheses/H032.md) and [showing what A does](hypotheses/H003.md) are separate questions.

## What do the ray and shark sequences tell us?

We checked three sites from [Pond’s review](research/pondaudit/README.md). The [blonde ray](research/pondfish/README.md) matches all 42 predicted human amino acids. The elephant shark and Greenland shark each match 41. None has the standard B start at the human distance.

The [three proposed sites near the end of A](research/pondaudit/TAIL.md) match in all 38 references from an earlier comparison. So do 34 of the remaining 39 positions. The sequence alone cannot tell us whether A [binds zinc](hypotheses/H033.md) or [forms a disulfide bond](hypotheses/H034.md).

## What changed as the cells became neurons?

One human study found two versions of the RNA message from LINC03112. One contains the full 129 letters. The other leaves them out. As the cells developed, the version with the sequence became much more common.

[![The share of reads assigned to the version containing the 129 letters rose from 3.25% in stem cells to 10.81% at an intermediate stage and 79.33% in cortical neurons. Three cell stocks came from one donor.](visuals/rna-share.svg)](experiments/E011.md)

**The large change comes from one donor.** In [12 other donors](experiments/E014.md), neurons had more RNA over the 129 letters. They also had more RNA over the part that both versions share. Those short reads cannot tell us how much the share of complete versions changed. [See the replication tests](research/replication_summary.md).

**A clue about the mechanism.** A [study of RNA beginnings](experiments/E054.md) found a shift towards the start linked to the recipe. Only one of four cell lines had enough data. The [human ribosome test](experiments/E058.md) examines the next step.

## Do apes have different start signals?

**Many monkeys share both human start sequences.** B starts 106 letters before A on a human RNA that contains both sites. In the [comparison of 195 mammal references](research/kozak/README.md), all 17 apes and 94 of 117 monkeys matched all 17 letters around each human start. A [model](experiments/E076.md) gives A a higher score in isolation. B comes first. We cannot tell how many ribosomes use each site.

The clearer difference is the predicted **stop** for B. All 17 apes and none of the 117 monkeys had the human stop. [Five other mammals](research/kozak_mammals/README.md) also had it. See [how one letter can alter B and preserve A](research/kozak/overlap.svg).

[Chicken and one zebrafish copy](experiments/E080.md) match all 42 predicted human amino acids in A. Neither has the human B start at the same position. This helps explain why the [original conjecture](experiments/E081.md) concerns A across jawed vertebrates.

## Four tests on 20 December 2026

**Human neurons gave a signal near a second reading start.** A ribosome can start reading 106 letters before A. We call that recipe B. In the [main test](research/initiation/README.md), we counted 13 reads near B in treated samples and two in controls. The counts near A were one and zero. The treatment makes starts easier to see. An [independent calculation on the same samples](experiments/E060.md) also found a signal near B. Too few fragments told us [which recipe the ribosome continued to read](experiments/E059.md). We cannot infer which peptide the cell makes more often.

| Question | New evidence |
|---|---|
| What could control copying? | [MXI1](hypotheses/H025.md) is a candidate. Changes in cell division could explain the association. |
| Does RNA last longer? | [Processed RNA increased](experiments/E066.md) relative to a section that cells usually remove. We cannot separate production, processing and lifetime. |
| Does the pattern occur in other animals? | [Zebrafish](experiments/E069.md) had RNA signal over one copy of A in 0 of 54 early samples and 18 of 20 late samples. These are whole animals. An [adult chicken brain RNA](experiments/E068.md) contains the entire recipe. |

## What does the evidence support?

| Finding | What it tells us | Follow the evidence |
|---|---|---|
| **30 of 38** animal sequences predicted exactly the same 42 amino acids as humans. | Even when the DNA changes, it often preserves the protein instructions. | [Compare genomes](experiments/E001.md) · [Check the final seven amino acids](experiments/E003.md) |
| Only **12 of 10,000** rearrangements of the proposed peptide had an equally strong or stronger water-repelling section. | Part of the peptide could hold it in a membrane. Its location in living cells is unknown. | [Membrane prediction](hypotheses/H015.md) |
| **No convincing detection** of the finished peptide in our searches. | The methods could miss a short, rare peptide. We cannot infer that the peptide is absent. | [Intact peptide](experiments/E091.md) · [Control results](experiments/E092.md) · [Neural search lists](experiments/E086.md) |
| **0 of 4** starting angles passed a test with a known pump partner. | The simulation could not reliably recover known contacts. We stopped before repeating the human test. | [Decision rule](research/sarcolipin/PLAN.md) · [Result](experiments/E051.md) · [Why the distinction matters](experiments/E053.md) |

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

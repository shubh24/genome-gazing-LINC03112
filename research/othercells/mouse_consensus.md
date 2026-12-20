# Mouse sequence agreement and alternative joins

Six reads aligned across all 129 recipe positions and both expected joins. Four came from the adult pool, one from the E17.5 pool and one from the P1.5 pool. No single read matched all 129 letters exactly.

## Agreement across the six reads

A strict majority supported the reference letter at every position. All six reads agreed at 111 positions. Five agreed at 15 positions and four agreed at three positions. There were 13 substitutions, 8 deleted letters and 15 inserted letters in 10 insertion events. No insertion or deletion had majority support. These differences may be sequencing errors.

The search selected reads for similarity to the reference. It also used the reference to choose the endpoints of the aligned segment. These choices can favor the reference. To check the effect of the alignment template, I used each observed segment as the template in turn. I realigned all six segments to each template. Three templates gave the same complete majority sequence as the reference. The other three left one or two unresolved calls, including one uncertain insertion. This check cannot remove the original selection bias. The six reads come from three amplified pools. They need not represent six independent RNA molecules.

The calculation permits gaps. Every substitution or gap letter costs three points. A match adds two points. The alignment covers the template and allows extra query bases at both ends. The strict majority threshold is four of six for each letter, deletion and insertion string. Extra terminal sequence outside the aligned interval is not an insertion.

## Other first exon boundaries

Two adult reads in SRR14630756 support a different first splice boundary. In records 2080787 and 2385633, the alternative join connects chromosome 7 position 492818 to 493313. Its alignment scores improve by 258 and 261 points over the original model. The segments before the join align to the same local region at 94% and 98% identity. The sequence has the usual GT and AG splice signals. The two records can come from the same amplified molecule. Local repeated sequences can also affect placement.

These reads begin their upstream alignments at 492666 and 492676. The recipe spans 492541 to 492669. Neither read covers the start of the recipe. This evidence supports a possible change in the end of the first exon. It does not demonstrate a different first exon that skips the recipe. Other downstream-only reads have little upstream sequence or partial coverage of the same exon. I found no convincing evidence for recipe exclusion in this screen.

## Reproduction

Run python3 consensus.py and python3 alternative.py after the analysis in [mouse_long.md](mouse_long.md). See [consensus.csv](consensus.csv), [template_check.csv](template_check.csv) and [upstream.csv](upstream.csv). The alternative search tests GT donors 150 to 339 letters after the recipe start and the two known acceptors. The upstream segment also undergoes a separate local search in the 3,772 letters before the earlier acceptor. Treat candidate boundaries with no score improvement as uninformative.

# Which other proteins occur near the two RNA starts?

We found four candidate proteins near the start of the version that contains the 129 letters. Their neural cell peaks fall near this start. None covers the exact start. These measurements cannot identify which protein controls RNA production.

## Neural samples

The table gives the shortest distance in DNA bases from each start to an individual ChIP-seq peak. A peak is a region with evidence that the protein associates with DNA. The protein can also attach through another protein. We kept the sample labels from UCSC.

| RNA version | Sample | Protein | Distance | ENCODE experiment |
|---|---|---|---:|---|
| With sequence | Neural cell | SMC3 | 62 | [ENCSR404BPV](https://www.encodeproject.org/experiments/ENCSR404BPV/) |
| With sequence | Neural cell | MXI1 | 204 | [ENCSR934NHU](https://www.encodeproject.org/experiments/ENCSR934NHU/) |
| With sequence | Neural cell | RAD21 | 269 | [ENCSR198ZYJ](https://www.encodeproject.org/experiments/ENCSR198ZYJ/) |
| With sequence | Neural progenitor cell | EZH2 | 334 | [ENCSR069DPL](https://www.encodeproject.org/experiments/ENCSR069DPL/) |
| Without sequence | Bipolar neuron | CTCF | 187 | [ENCSR619IUE](https://www.encodeproject.org/experiments/ENCSR619IUE/) |
| Without sequence | Neural cell | RAD21 | 222 | [ENCSR198ZYJ](https://www.encodeproject.org/experiments/ENCSR198ZYJ/) |
| Without sequence | Neural progenitor cell | CTCF | 249 | [ENCSR125NBL](https://www.encodeproject.org/experiments/ENCSR125NBL/) |

RAD21 appears near both starts in the same experiment. In H1 embryonic stem cells an [RBBP5 peak](https://www.encodeproject.org/experiments/ENCSR000AQC/) spans the start with the sequence. The EZH2 peak spans 1,668 bases. A broad peak cannot identify the exact site. The other start has a nearby transcript on the opposite strand. These experiments use different samples and proteins. They cannot establish the direction of an effect, its target, or when binding changes. A missing peak can also mean the protein was never tested in a cell type.

## Repeat the search

Run `python3 scan.py` here with Python 3.11 and curl. Use the [RNA starts](../longreads/locus.gtf) on GRCh38 X at 2,584,611 and 2,609,183. These are one-based coordinates. We searched 1,000 bases on each side. The shared X and Y region limits mapping. We used only X.

The script retrieves the [UCSC cluster track](https://genome.ucsc.edu/cgi-bin/hgTrackUi?db=hg38&g=encRegTfbsClustered) and joins the [sources](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/encRegTfbsClusteredSources.txt.gz) to the [inputs](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/encRegTfbsClusteredInputs.txt.gz). This historical track does not include every public experiment. The [cluster table](clusters.csv) has 11 and 88 distinct protein labels across all samples. The number of tests differs by protein and sample.

The [individual peaks](peaks.csv) use the UCSC encTfChipPk tracks for the four selected sample labels. The program removes identical intervals within each source file at each start. Interval starts count from zero. Ends are exclusive. Source clusters can extend beyond an individual peak. For example, a CTCF cluster spans the second start but the neural progenitor cell peak is 249 bases away.

The next test needs matched stages with measurements of binding and new RNA from each start. Compare the two starts in the same samples. A causal claim also requires evidence that a change in the candidate protein changes start use.

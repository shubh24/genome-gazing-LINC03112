# Evidence for humans and agents

[Home](../README.md) · [Map](../MAP.md) · [Analysis index](../experiments/README.md) · [Contributing](../AGENTS.md)

The four UTF-8 JSON arrays in this directory are the source for the indexes and individual pages. The original reports contain the full methods and interpretation. The JSON records describe our assessment of those reports. They do not replace the data.

| File | Identifier | Contents |
|---|---|---|
| [hypotheses.json](hypotheses.json) | `H001` and up | Question, topic, status, assessment, an alternative, a useful test and an observation that would weaken the proposal |
| [experiments.json](experiments.json) | `E001` and up | Question, topic, kind, method, result, limit, datasets, reports and selected artifacts |
| [relationships.json](relationships.json) | One unique experiment and hypothesis pair | Direction of the evidence for that particular question |
| [datasets.json](datasets.json) | Stable short name, such as `dozen` | Source group, study or resource labels and a report with provenance |

Paths are relative to the repository root. The arrays use string fields except for `datasets`, `reports`, `artifacts` and `accessions`, which are lists of strings. The [validator](../scripts/guide.py) defines required fields and accepted values. IDs stay fixed as evidence changes. H001–H012 follow the numbering of the [original register](../docs/HYPOTHESES.md). Later IDs separate narrower questions. E numbers identify analyses and checks. They do not count independent biological experiments or imply execution order.

## Read a record

Run from the repository root with Python 3.11 or later. These commands read the saved register without a network connection.

```sh
python3 scripts/guide.py --show H001
python3 scripts/guide.py --show E011
python3 scripts/guide.py --show dozen
```

Each query returns the four arrays for the selected links. A hypothesis query returns its experiments. An experiment query returns all its hypotheses. A source query returns analyses using that source and all their related questions. The output includes the other sources of those analyses. To expand a result, query another ID.

Try this path through the data

[H001](../hypotheses/H001.md) → [E011](../experiments/E011.md) → [atlas](../docs/REFERENCES.md#atlas) → [original counts](../research/longreads/groups.csv).

## Interpret the terms

- **Supported** means the stated pattern has clear evidence within its scope. **Partial** means the evidence covers only part of the claim. **Mixed** means comparisons differ. **Weakened** means an important prediction failed. **Open** means the evidence cannot decide the question.
- **Supports** and **weakens** refer to a specific link between a test and a hypothesis. **Mixed** indicates conflicting results within the test. **Inconclusive** means the test tried to answer the question but could not. **Context** marks a related observation that cannot decide it.
- A **comparison** contrasts groups or sequences. A **screen** searches for candidates. A **review** evaluates a published summary. A **reanalysis** revisits existing observations. A **model** calculates a prediction. A **control** tests a method. These labels describe the main purpose of a record.
- A source group can contain several accessions or different names for the same study. One donor can occur in several groups. Check identity and sample overlap in the reports before combining data. Do not count supporting links as votes or convert these labels into probabilities.

## Update the guide

Edit the four registers, then run the following commands.

```sh
python3 scripts/guide.py --write
python3 scripts/guide.py --check
python3 scripts/check.py
```

The writer updates the map, indexes, individual hypothesis and experiment pages, source index and RNA chart. Other narrative pages need manual review. Use the original methods to repeat a calculation. The guide does not run a simulation or download data.

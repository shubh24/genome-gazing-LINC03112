# Research updates

Use ASD-STE100 Simplified Technical English for reports to the user. Use short sentences in research notes. Define each technical term.

- For each test, save the question, prediction, data source, accession, reference version, procedure, code, counts, units, controls, exclusions and limits. Include failed tests.
- Update README.md and docs/LOG.md in the same commit as each new result. Update docs/HYPOTHESES.md when a prediction changes. Link the detailed report. Preserve earlier decisions and explain corrections.
- Include exact commands and dependencies in the methods. Record checksums if available. Separate a new calculation on old data from independent replication. Separate donors, cell stocks, runs and reads.
- Keep raw downloads, personal details, donor identifiers, private chat text and credentials out of Git. Check disk space before downloads. Stage selected files. Check the staged diff and run python3 scripts/check.py before a push.
- Keep the repository private until the owner explicitly requests a change. Do not assign a license without the owner's decision.

## Navigate the investigation

1. Read [the current overview](README.md), [open tests](ROADMAP.md) and [evidence definitions](evidence/README.md).
2. Use `python3 scripts/guide.py --show H001` for a question, `--show E011` for a test or `--show dozen` for a source group. Follow the reports and their methods before drawing conclusions.
3. Check [past limits](docs/NEGATIVE_RESULTS.md) and [sample overlap](docs/REFERENCES.md). Check the actual counts and units. Keep pooled counts, individual donors and technical repeats separate.
4. Run `python3 scripts/check.py` for offline verification. Some original reproduction scripts download large files or overwrite outputs. Read their methods before running them.

## Maintain the guide

- Assign the next unused H or E ID. Never change an existing ID to describe a different question or test. Keep previous results and note any correction in the log.
- Add each analysis with a report, dataset keys and evidence links in [the registers](evidence/README.md). Include controls, failures and limits. Use the same dataset key for reused samples. State specifically which earlier analysis used them.
- Update each affected hypothesis by reasoning about the evidence. Do not infer a status from a count of links. Mark exploratory tests. Record deliberate decision rules before inspecting results when possible.
- Run `python3 scripts/guide.py --write`, review the generated changes and run `python3 scripts/check.py`. Edit the registers instead of the generated pages. Keep README.md, RESEARCH.md, DISCOVERIES.md, ROADMAP.md and the dated log consistent.

# Research updates

Use ASD-STE100 Simplified Technical English for reports to the user. Use short sentences in research notes. Define each technical term.

- For each test, save the question, prediction, data source, accession, reference version, procedure, code, counts, units, controls, exclusions and limits. Include failed tests.
- Update README.md and docs/LOG.md in the same commit as each new result. Update docs/HYPOTHESES.md when a prediction changes. Link the detailed report. Preserve earlier decisions and explain corrections.
- Include exact commands and dependencies in the methods. Record checksums if available. Separate a new calculation on old data from independent replication. Separate donors, cell stocks, runs and reads.
- Keep raw downloads, personal details, donor identifiers, private chat text and credentials out of Git. Check disk space before downloads. Stage selected files. Check the staged diff and run python3 scripts/check.py before a push.
- Keep the repository private until the owner explicitly requests a change. Do not assign a license without the owner's decision.

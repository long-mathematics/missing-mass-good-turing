# Research workflow

- Preserve original mathematical claims; do not silently strengthen a lemma or label a conjecture as a theorem.
- Treat manuscript proofs as claims requiring human verification, not as certificates furnished by a Python test.
- Record the exact statement, assumptions, equality cases, and proof dependencies of each revised theorem.
- For changes to mathematical proofs, describe the check performed and unresolved gaps in the pull request.
- Keep `papers/*.tex` and `papers/*.pdf` in sync; compile after modifying source and inspect warnings.
- Run `python3 -m unittest discover -s tests -v` where tests exist.
- Make changes on a feature branch; request review and squash merge after successful CI.
- Maintain the status ledger in `docs/STATUS.md` and the cross-project map in `../RESEARCH_MAP.md`.

# Skill index

The existing [AGENTS.md](AGENTS.md) defines the operating contract. These
playbooks are documentation for a human or compatible assistant; their
presence does not mean an autonomous runtime is running.

- [Dose Response Analysis](skills/dose-response-analysis.md)
- [Evidence Handoff Review](skills/evidence-handoff-review.md)
- [Hit Confirmation Plan](skills/hit-confirmation-plan.md)
- [Plate Qc Triage](skills/plate-qc-triage.md)
- [Positional Artefact Review](skills/positional-artefact-review.md)
- [Worklist Generation](skills/worklist-generation.md)

The evidence-handoff example is a deterministic, offline metadata check.
Bundled examples are synthetic and not validated for clinical or regulatory use.

<!-- review-case -->
## Laboratory informatics example

[The spreadsheet has a map. Which one?](skills/review-plate-map-version/SKILL.md) · [Metadata exercise](examples/evidence_case.json) · [Expected JSON](examples/expected-handoff.json)

Request the map revision from the data owner and match it to the archived export.

<!-- report-review -->
## Report review

[Can the two exports be joined?](SHOWCASE.md) · [Skill](skills/check-report/SKILL.md) · [Offline reviewer](agents/report.py)

A matching key does not establish measurement quality.

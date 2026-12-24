# Lab informatics: Can the two exports be joined?

Check for duplicate identifiers, then compare plate and well keys across files.

**Source:** data/plate_map.csv, data/plate_readings.csv in `hts-lab-robotics-interface`. The download includes the aggregate snapshot,
not the underlying dataset. These are synthetic project examples or software checks.

| Measure | Value |
| --- | ---: |
| Map entries | 1,536 |
| Matching keys | 1,536 |

**Calculation:** 1,536 ÷ 1,536 × 100 = 100%

The two files agree on identifiers. This removes one source of ambiguity before someone reads the report. **Limit:** A matching key does not establish measurement quality.

## Reproduce the calculation

From the extracted folder or repository root, use Python 3.11 or later. No dependencies or API keys are needed.

```console
python -m agents.report
python -m agents.report prompt
```

The first command calculates the [result](examples/report-result.json) from the
[source snapshot](examples/report-input.json). It does not rerun the underlying study.
The second prints the [model prompt](examples/report-prompt.txt) locally.

## Check a Claude or ChatGPT answer

Optionally paste only the supplied prompt into a new chat. Save the JSON reply without
Markdown fences as `reply.json`. Use `Get-Content -Raw reply.json | python -m agents.report check`
in PowerShell or `python -m agents.report check < reply.json` in a POSIX shell.
Try removing a source in a copy: the checker should reject it. No data is sent automatically.
Agreement checks arithmetic and provenance, not scientific validity.

[Review skill](skills/check-report/SKILL.md) · Research and education only. Human review required.

---
name: check-report
description: Reconcile the aggregate figures in the lab informatics example and verify a proposed JSON summary.
---

# Can the two exports be joined?

1. Use `examples/report-input.json` only. The figures are a snapshot from data/plate_map.csv, data/plate_readings.csv.
2. Check for duplicate identifiers, then compare plate and well keys across files. Keep the units and source references together.
3. Run `python -m agents.report` and compare with `examples/report-result.json`.
4. To evaluate a model answer, pass its raw JSON to `python -m agents.report check` on standard input.
   Reject mismatched values, missing sources and changed review status.
5. Explain this limit: A matching key does not establish measurement quality. Leave approval to a human.

# Evidence handoff review

Run `python -m agents.showcase_agent` to check the bundled synthetic records for
missing metadata. Inspect `examples/evidence_case.json` and compare the output
with `examples/evidence_result.json`. A flagged field is a documentation gap,
not a scientific conclusion. Hand the result to a human reviewer.

This deterministic demonstration uses no model, external service, real
patient data, or laboratory control. It does not execute the other skills.

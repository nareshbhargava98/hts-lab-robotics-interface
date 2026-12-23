---
name: plate-qc-triage
description: Assess plate-level assay quality, decide pass/fail, and recommend whether a plate should be re-run before any hit selection.
---

# Plate QC triage

Use this workflow before anyone looks at hit lists. A plate that fails QC must
not contribute hits.

## Inputs

- `plate_readings.csv` (`plate_id`, `well`, `value`)
- `plate_map.csv` (`plate_id`, `well`, `compound_id`, `concentration_um`, `control_type`)
- Acceptance thresholds, default Z' >= 0.5, control %CV <= 20, signal window >= 2

## Steps

1. Load the readings and merge the plate map:
   `from htslab.pipeline import load_screen; plates = load_screen(readings, plate_map)`
2. For each plate call `htslab.qc.assess_plate(plate, QCThresholds(...))`.
3. Record Z'-factor, Z-factor, signal window, signal-to-background, SSMD,
   control %CV and the Welch t-test p-value for control separation.
4. Group plates into `PASS`, `BORDERLINE` (passes Z' but fails one secondary
   criterion) and `FAIL`.
5. For every failing plate run `htslab.normalize.detect_edge_effect` and
   `median_polish` to say *why* it failed: dispense drift, edge warming,
   compromised controls or simply low dynamic range.

## Output contract

A table with one row per plate (`plate_id`, metrics, `gate`, `failures`) and a
short written recommendation per failing plate: re-run, re-read, accept with
positional correction, or escalate for assay development.

## Boundaries

- Do not drop individual wells to make a plate pass.
- Do not call hits on a failing plate; say so explicitly instead.
- State that all conclusions are limited to synthetic or user-supplied data and
  carry no clinical meaning.

---
name: worklist-generation
description: Build and sanity-check an abstract, vendor-neutral liquid-handling worklist for cherry-picking or serial dilution.
---

# Worklist generation

The worklist model in this repository is deliberately vendor-neutral: source
and destination labware, wells, volume, tip policy, liquid class and mix steps.
Exporters write a plain pick-list CSV and a generic JSON protocol defined in
this repository. Translating to a particular instrument is a separate exporter
that the user writes against their own instrument documentation.

## Steps

1. Choose the job: cherry-pick (`build_cherry_pick`) or serial dilution
   (`build_serial_dilution`).
2. Declare every labware item with its plate density and role before adding
   transfers; transfers referencing unknown labware are rejected.
3. Build the transfers, setting `tip_policy` deliberately: use
   `new_tip_each_transfer` for anything that can carry over compound.
4. Call `Worklist.validate()` and resolve every reported problem. Repeated
   dispense into one destination without a mix step is reported as a problem.
5. Review `Worklist.summary()`: transfer count, total volume, estimated tips.
6. Export both formats and keep them together with the analysis report.

## Output contract

`<name>.csv` (one row per transfer) and `<name>.json` (schema
`htslab-worklist/1`), plus a short summary stating transfer count, total
volume, estimated tip consumption and the dead volume assumed per source well.

## Boundaries

- Never claim compatibility with a named instrument or vendor file format.
- Volumes below the assumed minimum transfer volume of the target platform must
  be flagged rather than silently rounded.
- The generated worklist is a planning artefact; a human remains responsible
  for reviewing it before any instrument is run.

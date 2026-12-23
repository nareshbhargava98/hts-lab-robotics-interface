---
name: positional-artefact-review
description: Detect and correct row, column and edge artefacts on screening plates, and report how much the hit list changes as a result.
---

# Positional artefact review

Systematic position-dependent signal is the most common source of false
positives in plate screening. This workflow quantifies it before and after
correction.

## Steps

1. Normalise the plate against its raw controls
   (`htslab.normalize.percent_inhibition`), so that controls keep their role.
2. Run `median_polish` on the sample field; report the largest absolute row
   effect and column effect in percent-inhibition units.
3. Run `detect_edge_effect` (Mann-Whitney U, border wells versus interior) on
   the normalised plate; record the median shift and p-value.
4. Apply `correct_positional_effects` and repeat step 3 on the corrected plate.
5. Call hits with and without the correction and compare the two hit sets:
   hits gained, hits lost, and whether lost hits were concentrated on the plate
   border.

## Output contract

Per plate: `row_effect_max`, `col_effect_max`, `edge_p_before`,
`edge_p_after`, `median_shift_before`, `median_shift_after`, `hits_before`,
`hits_after`, `hits_only_before`, `hits_only_after`.

## Judgement rules

- Correction is justified when the edge test is significant before and not
  after, and the hit count does not collapse.
- A correction that removes most hits suggests the plate signal itself is the
  artefact; flag for re-run rather than publish the corrected hit list.
- Never apply the correction silently: always report the before/after pair.

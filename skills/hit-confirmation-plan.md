---
name: hit-confirmation-plan
description: Turn a primary-screen hit list into a replicate-confirmed, prioritised follow-up set with explicit selection criteria.
---

# Hit confirmation plan

## Steps

1. Call hits per plate with `htslab.hits.call_hits` using a robust z-score
   threshold (default 3.0) on percent inhibition.
2. Join replicate plates by compound identifier and compute
   `replicate_concordance`: Jaccard overlap, Pearson and Spearman correlation.
3. Keep only `confirmed_hits` - compounds called in the same direction in both
   replicates.
4. Rank confirmed hits by the lower of the two replicate activities, which is
   the conservative choice.
5. Flag likely artefacts for manual review: wells on the plate border, wells
   adjacent to a control column, and compounds that are hits in every assay
   they appear in (frequent hitters).

## Output contract

`compound_id`, `plate_id`, `well`, `activity_r1`, `activity_r2`, `robust_z_r1`,
`robust_z_r2`, `rank`, `flags`, `decision` where decision is one of
`confirm`, `review`, `deprioritise`.

## Boundaries

- A disproportionate hit rate (say above 5% of the sample field) means the
  threshold or the assay is wrong; report that rather than a long hit list.
- Potency is not established by a primary screen; do not report IC50 values
  from single-concentration data.

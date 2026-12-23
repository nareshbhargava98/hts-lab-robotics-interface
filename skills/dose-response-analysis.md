---
name: dose-response-analysis
description: Fit four-parameter Hill curves to concentration-response data and judge which potency estimates are trustworthy.
---

# Dose-response analysis

## Steps

1. Load long-format data (`compound_id`, `concentration_um`,
   `percent_inhibition`) with `htslab.pipeline.load_dose_response`.
2. Fit each compound with `htslab.doseresponse.fit_dose_response`, which
   returns IC50/EC50, Hill slope, fitted top and bottom, a 95% confidence
   interval derived from the parameter covariance, R^2 and RMSE.
3. Apply `quality_flag` and review every curve that is not `acceptable`.
4. Check that the concentration range actually brackets the inflection point:
   an IC50 outside the tested range is an extrapolation, not a measurement.
5. Report potency as the fitted value with its interval, never as a bare
   number.

## Output contract

`compound_id`, `ic50_um`, `ci_low`, `ci_high`, `hill`, `top`, `bottom`,
`r_squared`, `n_points`, `quality`, `notes`.

## Judgement rules

- Hill slopes far from 1 (say below 0.5 or above 3) suggest aggregation,
  cooperativity or a fitting problem; call it out.
- A confidence interval spanning more than one log unit means the potency is
  not determined; recommend extra concentrations instead of reporting a value.
- Curves with fewer than four distinct concentrations are not fitted.

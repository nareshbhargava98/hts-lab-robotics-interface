# Lab informatics | Can the two exports be joined?

Check for duplicate identifiers, then compare plate and well keys across files.

[![Map entries: 1,536 · Matching keys: 1,536](media/review.gif)](media/showcase.mp4)

**1,536 ÷ 1,536 × 100 = 100%** · Map entries: 1,536 · Matching keys: 1,536

The two files agree on identifiers. This removes one source of ambiguity before someone reads the report. A matching key does not establish measurement quality.

[See the calculation](SHOWCASE.md) · [Source figures](examples/report-input.json) · [Result](examples/report-result.json) · [HD video](media/showcase.mp4) · [Still image](media/showcase-poster.png)

Run `python -m agents.report` locally or [check an answer from Claude or ChatGPT](SHOWCASE.md#check-a-claude-or-chatgpt-answer).
[Agents](AGENTS.md) · [Skill library](SKILLS.md) · [Report skill](skills/check-report/SKILL.md)

Synthetic project example or software check. The 3D artwork is illustrative. Research and education only.

## Original toolkit: hts-lab-robotics-interface
<!-- review-end -->

![Python](https://img.shields.io/badge/python-3.11%2B-blue)
![License](https://img.shields.io/badge/license-MIT-green)
![Status](https://img.shields.io/badge/status-research%20prototype-orange)
![Data](https://img.shields.io/badge/data-synthetic%20only-lightgrey)
![Tests](https://img.shields.io/badge/tests-69%20passing-brightgreen)

High-throughput screening (HTS) analytics plus vendor-neutral lab-automation
worklist generation, implemented on numpy, scipy and the Python standard
library only.

## Problem statement

A primary screen produces hundreds of thousands of single-well measurements,
and nearly all of the interesting decisions are made in the thin layer between
the plate reader and the hit list:

- **Is the plate usable at all?** Without a defensible separation between
  controls, a hit list is noise with a ranking.
- **Is the signal positional rather than pharmacological?** Edge wells
  evaporate and warm differently from interior wells, and dispense drift
  produces row or column gradients. Both masquerade as activity.
- **Does the hit reproduce?** A statistical outlier on one plate is not a
  finding until a replicate agrees with it.
- **Is the potency real?** Follow-up requires a concentration-response curve
  with an interval attached, not a single number.
- **Can the follow-up actually be executed?** Cherry-picking and dilution
  series have to become an explicit transfer plan with volumes, tips and mixing
  before anyone touches an instrument.

Getting this wrong is expensive in drug discovery: false positives consume
confirmation and medicinal-chemistry effort, and false negatives silently
discard chemical matter that is never revisited. This repository implements the
standard, openly published statistics for those decisions and makes every
threshold explicit, so that a hit list can be audited rather than trusted.

## Architecture

```mermaid
flowchart TD
    subgraph Input
        A1[plate_readings.csv<br/>plate_id, well, value]
        A2[plate_map.csv<br/>compound, concentration, control_type]
        A3[dose_response.csv<br/>compound, concentration, response]
    end

    A1 --> B[plates.py<br/>well mapping, geometry,<br/>96 / 384 / 1536]
    A2 --> B
    B --> C[qc.py<br/>Z-prime, Z-factor, signal window,<br/>S/B, SSMD, CV, Welch test]
    C -->|gate PASS / FAIL| D[normalize.py<br/>percent of control /<br/>percent inhibition]
    D --> E[normalize.py<br/>median polish +<br/>edge-effect test]
    E --> F[hits.py<br/>robust z-score, MAD,<br/>threshold gating]
    F --> G[hits.py<br/>replicate concordance,<br/>confirmed hits]
    A3 --> H[doseresponse.py<br/>4-parameter Hill fit,<br/>IC50 + 95% CI]
    G --> I[worklist.py<br/>abstract transfer model]
    I --> J1[pick-list CSV]
    I --> J2[generic JSON protocol]
    G --> K[cli.py<br/>readable report]
    H --> K
    C --> K
    K --> L[screen_report.json]

    S[simulate.py<br/>seeded synthetic data] -.-> A1
    S -.-> A2
    S -.-> A3
```

## Quickstart

```powershell
cd hts-lab-robotics-interface
pip install -e .

# regenerate the bundled synthetic dataset (deterministic)
hts-lab simulate --out data

# full pipeline: QC, artefact correction, hit calling, potency, worklists
hts-lab analyse data\plate_readings.csv --plate-map data\plate_map.csv ^
        --dose-response data\dose_response.csv --out out

# simulate (if needed) and analyse in one step
hts-lab demo

# a standalone serial-dilution worklist
hts-lab worklist --name drc-dilution --start-wells A01 A02 A03 --steps 8 --out out
```

Without installing, `python main.py` runs the same demo straight from the
source tree.

Run the tests with `python -m pytest -q`.

## Input and output schemas

### Input: plate readings CSV

| column | type | notes |
| --- | --- | --- |
| `plate_id` | string | groups rows into plates |
| `well` | string | `A1`, `A01`, `AF48`; case-insensitive, padding optional |
| `value` | float | raw instrument signal; blank means missing well |
| `readout` | string | optional label, carried through |

### Input: plate map CSV

| column | type | notes |
| --- | --- | --- |
| `plate_id` | string | `*` or `ALL` applies the map to every plate |
| `well` | string | canonicalised to the plate's own padding |
| `compound_id` | string | blank for control wells |
| `concentration_um` | float | blank allowed |
| `control_type` | enum | `sample`, `positive`, `negative`, `blank`, `empty` |

`positive` means the high-signal reference (for example vehicle-only wells);
`negative` means the low-signal or full-effect reference.

### Input: dose-response CSV

| column | type | notes |
| --- | --- | --- |
| `compound_id` | string | groups the series |
| `concentration_um` | float | must be positive |
| `percent_inhibition` | float | response variable |
| `replicate` | int | optional |
| `true_ic50_um` | float | present only in the synthetic data, for validation |

### Output: `screen_report.json`

```text
plates[]            plate_id, qc{...}, edge_effect_before_correction{...},
                    edge_effect_after_correction{...}, row_effect_max_abs,
                    col_effect_max_abs, n_hits, hits[]
replicate_concordance{series}  n_compounds, n_hits_a, n_hits_b, n_hits_both,
                               jaccard, pearson_r, spearman_rho
confirmed_hits{series}         [compound_id, ...]
dose_response{compound}        bottom, top, ec50, log_ec50, hill,
                               ec50_ci_low, ec50_ci_high, r_squared, rmse,
                               n_points, quality
```

### Output: pick-list CSV (`htslab-worklist/1` companion)

```text
transfer_index,source_labware,source_well,destination_labware,destination_well,volume_ul,tip_policy,liquid_class,mix_volume_ul,mix_repeats,comment
0,SYN-PLATE-01-R1,A21,CHERRY-DEST-01,A01,2,new_tip_each_transfer,dmso,,,cherry-pick
1,SYN-PLATE-01-R1,D16,CHERRY-DEST-01,A02,2,new_tip_each_transfer,dmso,,,cherry-pick
```

The JSON protocol (`schema: "htslab-worklist/1"`) carries the same transfers
plus labware declarations, operator label, and a computed summary of transfer
count, total volume and estimated tip usage.

## Vendor neutrality

The worklist layer defines an **abstract** transfer model - source labware and
well, destination labware and well, volume, tip policy, liquid class, optional
mix step - and emits two open formats defined in this repository: a plain
pick-list CSV and a generic JSON protocol document. It deliberately does not
implement, reproduce, emulate or claim compatibility with any instrument
vendor's proprietary scripting language or file format. Adapting the abstract
worklist to a specific instrument is the job of a separate exporter that a user
writes against their own instrument documentation.

## Demo output

Captured from `python main.py` on the bundled synthetic dataset (seed
20260101):

```text
==============================================================================
HTS LAB ROBOTICS INTERFACE - SCREENING ANALYSIS REPORT
package version 0.1.0
Research and educational use only. Synthetic data only. Not validated for clinical, laboratory-operational or regulatory use.
==============================================================================

PLATE QUALITY CONTROL
plate_id                  Z-prime      SW     S/B     CV+     CV-    gate
------------------------------------------------------------------------------
SYN-PLATE-01-R1             0.821   15.57    9.94     4.7     6.2    PASS
SYN-PLATE-01-R2             0.766   10.55   10.03     6.5     4.9    PASS
SYN-PLATE-02-R1             0.605    4.97   10.27    11.0     9.0    PASS
SYN-PLATE-02-R2             0.652    6.14   10.38     9.6     9.4    PASS

POSITIONAL ARTEFACTS (median polish + edge test)
plate_id                   row_eff   col_eff   edge_p_raw  edge_p_corr
------------------------------------------------------------------------------
SYN-PLATE-01-R1                4.3       3.4      0.45990      0.93811
SYN-PLATE-01-R2                4.8       4.2      0.09192      0.54415
SYN-PLATE-02-R1               16.5       4.7      0.00000      0.31454
SYN-PLATE-02-R2               19.0       3.9      0.00000      0.39813

HIT CALLING (robust z-score on percent inhibition)
plate_id                  n_samples  n_hits  hit_rate_%
------------------------------------------------------------------------------
SYN-PLATE-01-R1                 320       6        1.88
SYN-PLATE-01-R2                 320      11        3.44
SYN-PLATE-02-R1                 320       8        2.50
SYN-PLATE-02-R2                 320       7        2.19

REPLICATE CONCORDANCE
plate_series              n_cmpd  hits_r1  hits_r2   both  jaccard  pearson
------------------------------------------------------------------------------
SYN-PLATE-01                 320        6       11      6    0.545    0.715
SYN-PLATE-02                 320        8        7      6    0.667    0.690
  SYN-PLATE-01: 6 confirmed -> SYN-00020, SYN-00087, SYN-00172, SYN-00202, SYN-00248, SYN-00317
  SYN-PLATE-02: 6 confirmed -> SYN-00610, SYN-00661, SYN-00731, SYN-00738, SYN-00748, SYN-00749

CONCENTRATION-RESPONSE (4-parameter Hill fit)
compound_id        IC50_uM                95% CI    hill      R2         quality   true_IC50
------------------------------------------------------------------------------
SYN-DRC-01           0.627        [0.524, 0.749]    1.44  0.9919      acceptable       0.621
SYN-DRC-02           0.448        [0.383, 0.523]    0.90  0.9968      acceptable       0.437
SYN-DRC-03           4.993        [4.302, 5.795]    1.32  0.9952      acceptable       3.966
SYN-DRC-04           3.441        [3.102, 3.818]    1.48  0.9971      acceptable       3.735
SYN-DRC-05           0.141        [0.122, 0.162]    1.27  0.9960      acceptable       0.151
SYN-DRC-06           4.340        [3.509, 5.367]    1.04  0.9938      acceptable       5.217

==============================================================================

wrote out\screen_report.json
wrote out\cherry_pick.csv (12 transfers)
wrote out\cherry_pick_protocol.json
```

Plate series 02 carries a deliberately injected row gradient and edge shift.
The edge test finds it in the raw data (p < 1e-5) and no longer finds it after
median-polish correction (p = 0.31 and 0.40), which is the behaviour the
correction is supposed to produce.

## Methods and citations

Only openly published methods are implemented, from their published
definitions; no text, data or code from any source is reproduced here.

- **Z'-factor and Z-factor** - Zhang JH, Chung TDY, Oldenburg KR (1999), *A
  Simple Statistical Parameter for Use in Evaluation and Validation of High
  Throughput Screening Assays*, Journal of Biomolecular Screening 4(2).
- **Strictly standardised mean difference (SSMD)** - Zhang XD (2007), Journal
  of Biomolecular Screening 12(5).
- **Robust median/MAD hit selection** - Malo N, Hanley JA, Cerquozzi S,
  Pelletier J, Nadon R (2006), *Statistical practice in high-throughput
  screening data analysis*, Nature Biotechnology 24(2); MAD consistency
  constant from Rousseeuw PJ, Croux C (1993), JASA 88(424).
- **Median polish** - Tukey JW (1977), *Exploratory Data Analysis*.
- **B-score style positional correction** - Brideau C, Gunter B, Pikounis B,
  Liaw A (2003), *Improved statistical methods for hit selection in
  high-throughput screening*, Journal of Biomolecular Screening 8(6).
- **Mann-Whitney U rank test** (edge-effect detection) and **Welch's
  unequal-variance t-test** (control separation) - standard non-parametric and
  parametric two-sample tests, via `scipy.stats`.
- **Four-parameter Hill / logistic concentration-response model** - Hill AV
  (1910), Journal of Physiology 40; fitted with
  `scipy.optimize.curve_fit`, with confidence intervals from the asymptotic
  parameter covariance and a Student *t* quantile.
- **Signal window, signal-to-background and assay acceptance conventions** -
  as described in the openly available NIH/NCATS *Assay Guidance Manual*.

## Disclaimer

This software is for **research and educational use only**. It is **not
validated** for clinical, diagnostic, laboratory-operational or regulatory use,
and must not be used to make decisions about any person. All bundled data is
**synthetic**, generated by the seeded script `src/htslab/simulate.py`; it does
not come from any real assay, compound library or laboratory, and no result
produced from it is a real scientific finding. The package makes no network
calls and ships no third-party or proprietary data. Any instrument worklist it
produces is a planning artefact that a qualified human must review before use.

## Author

**Naresh Vallakati** - computational pharmacologist.

MS in Pharmacology & Toxicology, Wright State University, Dayton OH (2025 -
present); B.Pharm, JNTU Hyderabad. Interests span quantitative pharmacology,
assay data analysis and laboratory automation, with an emphasis on making the
statistical decisions in early drug discovery explicit and reproducible.

GitHub: [nareshbhargava98](https://github.com/nareshbhargava98) -
nareshbhargava98@gmail.com


<!-- agent-showcase -->
## Synthetic agent showcase

See [SHOWCASE.md](SHOWCASE.md) for the source-linked report, animated walkthrough, and [SKILLS.md](SKILLS.md) index. The example is synthetic and not validated for clinical or regulatory use.

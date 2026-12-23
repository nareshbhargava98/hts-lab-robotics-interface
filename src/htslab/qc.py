"""Assay quality-control metrics for plate-based screening.

Implemented metrics are standard, openly published screening statistics:

* **Z'-factor** and **Z-factor** - Zhang, Chung & Oldenburg (1999),
  *Journal of Biomolecular Screening*, "A simple statistical parameter for use
  in evaluation and validation of high throughput screening assays".
* **Signal window** and **signal-to-background** - common assay-validation
  summaries described in the NIH/NCATS *Assay Guidance Manual*.
* **Strictly standardised mean difference (SSMD)** - Zhang (2007),
  *Journal of Biomolecular Screening*.
* **Coefficient of variation** - ordinary relative standard deviation.

Only the formulas are reimplemented here from their published definitions; no
text or code from any source is reproduced.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Sequence

import numpy as np
from scipy import stats

from .plates import Plate


def _clean(values: Sequence[float] | np.ndarray) -> np.ndarray:
    arr = np.asarray(values, dtype=float).ravel()
    return arr[np.isfinite(arr)]


def coefficient_of_variation(values: Sequence[float] | np.ndarray) -> float:
    """Percent coefficient of variation ``100 * sd / mean`` (sample sd)."""
    arr = _clean(values)
    if arr.size < 2:
        return float("nan")
    mean = float(np.mean(arr))
    if mean == 0.0:
        return float("inf")
    return float(100.0 * np.std(arr, ddof=1) / abs(mean))


def z_prime_factor(
    positive: Sequence[float] | np.ndarray,
    negative: Sequence[float] | np.ndarray,
) -> float:
    """Z'-factor computed from the two control populations.

    ``Z' = 1 - 3 * (sd_pos + sd_neg) / |mean_pos - mean_neg|``

    Perfectly separated controls with zero variance give exactly ``1.0``;
    overlapping controls give values below zero.
    """
    pos, neg = _clean(positive), _clean(negative)
    if pos.size < 2 or neg.size < 2:
        return float("nan")
    separation = abs(float(np.mean(pos)) - float(np.mean(neg)))
    spread = float(np.std(pos, ddof=1) + np.std(neg, ddof=1))
    if separation == 0.0:
        return float("-inf") if spread > 0 else float("nan")
    return float(1.0 - 3.0 * spread / separation)


def z_factor(
    samples: Sequence[float] | np.ndarray,
    reference: Sequence[float] | np.ndarray,
) -> float:
    """Z-factor of the sample field against a reference control population.

    Identical in form to the Z'-factor but using the test-compound wells in
    place of one control population, so it reflects the screen as run.
    """
    return z_prime_factor(samples, reference)


def signal_window(
    high: Sequence[float] | np.ndarray,
    low: Sequence[float] | np.ndarray,
) -> float:
    """Signal window ``(|mean_hi - mean_lo| - 3*(sd_hi + sd_lo)) / sd_hi``."""
    hi, lo = _clean(high), _clean(low)
    if hi.size < 2 or lo.size < 2:
        return float("nan")
    sd_hi = float(np.std(hi, ddof=1))
    sd_lo = float(np.std(lo, ddof=1))
    if sd_hi == 0.0:
        return float("inf")
    separation = abs(float(np.mean(hi)) - float(np.mean(lo)))
    return float((separation - 3.0 * (sd_hi + sd_lo)) / sd_hi)


def signal_to_background(
    high: Sequence[float] | np.ndarray,
    low: Sequence[float] | np.ndarray,
) -> float:
    """Ratio of the two control means."""
    hi, lo = _clean(high), _clean(low)
    if hi.size == 0 or lo.size == 0:
        return float("nan")
    denom = float(np.mean(lo))
    if denom == 0.0:
        return float("inf")
    return float(np.mean(hi) / denom)


def ssmd(
    positive: Sequence[float] | np.ndarray,
    negative: Sequence[float] | np.ndarray,
) -> float:
    """Strictly standardised mean difference between two control populations."""
    pos, neg = _clean(positive), _clean(negative)
    if pos.size < 2 or neg.size < 2:
        return float("nan")
    var = float(np.var(pos, ddof=1) + np.var(neg, ddof=1))
    if var == 0.0:
        return float("inf")
    return float((np.mean(pos) - np.mean(neg)) / np.sqrt(var))


@dataclass
class ControlSeparation:
    """Welch t-test comparison of the two control populations."""

    t_statistic: float
    p_value: float
    mean_difference: float
    n_positive: int
    n_negative: int


def control_separation(
    positive: Sequence[float] | np.ndarray,
    negative: Sequence[float] | np.ndarray,
) -> ControlSeparation:
    """Welch's unequal-variance t-test between positive and negative controls."""
    pos, neg = _clean(positive), _clean(negative)
    if pos.size < 2 or neg.size < 2:
        return ControlSeparation(
            float("nan"), float("nan"), float("nan"), int(pos.size), int(neg.size)
        )
    result = stats.ttest_ind(pos, neg, equal_var=False)
    return ControlSeparation(
        t_statistic=float(result.statistic),
        p_value=float(result.pvalue),
        mean_difference=float(np.mean(pos) - np.mean(neg)),
        n_positive=int(pos.size),
        n_negative=int(neg.size),
    )


@dataclass
class QCThresholds:
    """Acceptance thresholds applied when gating a plate.

    Defaults follow the widely used convention that a Z'-factor at or above
    0.5 denotes an excellent assay, with control %CV kept at or below 20%.
    """

    min_z_prime: float = 0.5
    min_signal_window: float = 2.0
    max_control_cv: float = 20.0
    max_separation_p: float = 0.01


@dataclass
class PlateQC:
    """Quality-control summary for one plate."""

    plate_id: str
    n_positive: int
    n_negative: int
    n_samples: int
    mean_positive: float
    mean_negative: float
    cv_positive: float
    cv_negative: float
    z_prime: float
    z_factor: float
    signal_window: float
    signal_to_background: float
    ssmd: float
    separation: ControlSeparation
    thresholds: QCThresholds = field(default_factory=QCThresholds)

    @property
    def failures(self) -> list[str]:
        """Human-readable list of the acceptance criteria that were not met."""
        out: list[str] = []
        t = self.thresholds
        if not np.isfinite(self.z_prime) or self.z_prime < t.min_z_prime:
            out.append(f"z_prime {self.z_prime:.3f} < {t.min_z_prime}")
        if not np.isfinite(self.signal_window) or self.signal_window < t.min_signal_window:
            out.append(
                f"signal_window {self.signal_window:.3f} < {t.min_signal_window}"
            )
        for name, cv in (("positive", self.cv_positive), ("negative", self.cv_negative)):
            if not np.isfinite(cv) or cv > t.max_control_cv:
                out.append(f"cv_{name} {cv:.2f}% > {t.max_control_cv}%")
        p = self.separation.p_value
        if not np.isfinite(p) or p > t.max_separation_p:
            out.append(f"control separation p {p:.3g} > {t.max_separation_p}")
        return out

    @property
    def passed(self) -> bool:
        return not self.failures

    def to_dict(self) -> dict[str, object]:
        return {
            "plate_id": self.plate_id,
            "n_positive": self.n_positive,
            "n_negative": self.n_negative,
            "n_samples": self.n_samples,
            "mean_positive": self.mean_positive,
            "mean_negative": self.mean_negative,
            "cv_positive": self.cv_positive,
            "cv_negative": self.cv_negative,
            "z_prime": self.z_prime,
            "z_factor": self.z_factor,
            "signal_window": self.signal_window,
            "signal_to_background": self.signal_to_background,
            "ssmd": self.ssmd,
            "separation_t": self.separation.t_statistic,
            "separation_p": self.separation.p_value,
            "passed": self.passed,
            "failures": self.failures,
        }


def assess_plate(plate: Plate, thresholds: QCThresholds | None = None) -> PlateQC:
    """Compute the full QC panel for one annotated plate."""
    thresholds = thresholds or QCThresholds()
    pos = plate.control_values("positive")
    neg = plate.control_values("negative")
    samples = np.array(
        [plate.value(w) for w in plate.sample_wells()], dtype=float
    )
    samples = samples[np.isfinite(samples)]
    return PlateQC(
        plate_id=plate.plate_id,
        n_positive=int(pos.size),
        n_negative=int(neg.size),
        n_samples=int(samples.size),
        mean_positive=float(np.mean(pos)) if pos.size else float("nan"),
        mean_negative=float(np.mean(neg)) if neg.size else float("nan"),
        cv_positive=coefficient_of_variation(pos),
        cv_negative=coefficient_of_variation(neg),
        z_prime=z_prime_factor(pos, neg),
        z_factor=z_factor(samples, neg) if samples.size else float("nan"),
        signal_window=signal_window(pos, neg),
        signal_to_background=signal_to_background(pos, neg),
        ssmd=ssmd(pos, neg),
        separation=control_separation(pos, neg),
        thresholds=thresholds,
    )

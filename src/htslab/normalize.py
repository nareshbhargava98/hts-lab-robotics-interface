"""Normalisation and positional-artefact correction for screening plates.

Control convention used throughout this package:

* ``positive`` wells are the high-signal reference (for example vehicle-only
  wells in an inhibition assay);
* ``negative`` wells are the low-signal reference (full-effect or background
  wells).

Methods implemented:

* Percent-of-control and percent-inhibition normalisation, as described in the
  NIH/NCATS *Assay Guidance Manual* chapters on HTS assay analysis.
* **Tukey's median polish** (Tukey, *Exploratory Data Analysis*, 1977) for
  additive row/column artefact removal, the basis of the B-score correction
  described by Brideau et al. (2003), *Journal of Biomolecular Screening*.
* An edge-effect test comparing border wells against interior wells with the
  Mann-Whitney U rank test.
"""

from __future__ import annotations

from dataclasses import dataclass
import warnings

import numpy as np
from scipy import stats

from .plates import Plate


@dataclass
class NormalisationResult:
    """Normalised plate plus the reference statistics used."""

    plate: Plate
    mean_positive: float
    mean_negative: float
    scale: str

    def to_dict(self) -> dict[str, object]:
        return {
            "plate_id": self.plate.plate_id,
            "scale": self.scale,
            "mean_positive": self.mean_positive,
            "mean_negative": self.mean_negative,
        }


def _control_references(plate: Plate) -> tuple[float, float]:
    pos = plate.control_values("positive")
    neg = plate.control_values("negative")
    if pos.size == 0 or neg.size == 0:
        raise ValueError(
            f"plate {plate.plate_id}: both positive and negative control wells "
            "are required for control-based normalisation"
        )
    return float(np.median(pos)), float(np.median(neg))


def percent_of_control(plate: Plate) -> NormalisationResult:
    """Scale each well to ``100 * (x - neg) / (pos - neg)``.

    A well behaving like the high-signal control scores ~100; a well behaving
    like the low-signal control scores ~0.
    """
    pos, neg = _control_references(plate)
    span = pos - neg
    if span == 0.0:
        raise ValueError(
            f"plate {plate.plate_id}: control medians are identical, "
            "normalisation is undefined"
        )
    values = 100.0 * (plate.values - neg) / span
    return NormalisationResult(plate.with_values(values), pos, neg, "percent_of_control")


def percent_inhibition(plate: Plate) -> NormalisationResult:
    """Scale each well to ``100 * (pos - x) / (pos - neg)``.

    Complement of :func:`percent_of_control`: a fully inhibited well scores
    ~100, an inactive well scores ~0.
    """
    result = percent_of_control(plate)
    inhibition = 100.0 - result.plate.values
    return NormalisationResult(
        result.plate.with_values(inhibition),
        result.mean_positive,
        result.mean_negative,
        "percent_inhibition",
    )


def robust_plate_normalise(plate: Plate) -> NormalisationResult:
    """Control-free normalisation to percent of the plate sample median.

    Useful when a plate has too few control wells, or when controls are
    suspected to be compromised.
    """
    sample_mask = plate.mask_of_type("sample")
    pool = plate.values[sample_mask] if sample_mask.any() else plate.values
    pool = pool[np.isfinite(pool)]
    if pool.size == 0:
        raise ValueError(f"plate {plate.plate_id}: no finite values to normalise")
    median = float(np.median(pool))
    if median == 0.0:
        raise ValueError(f"plate {plate.plate_id}: sample median is zero")
    return NormalisationResult(
        plate.with_values(100.0 * plate.values / median),
        median,
        0.0,
        "percent_of_plate_median",
    )


# -- positional artefact correction -------------------------------------


@dataclass
class MedianPolishResult:
    """Decomposition of a plate matrix into overall, row, column and residual."""

    overall: float
    row_effects: np.ndarray
    col_effects: np.ndarray
    residuals: np.ndarray
    iterations: int
    converged: bool

    @property
    def max_abs_row_effect(self) -> float:
        return float(np.nanmax(np.abs(self.row_effects)))

    @property
    def max_abs_col_effect(self) -> float:
        return float(np.nanmax(np.abs(self.col_effects)))


def median_polish(
    matrix: np.ndarray,
    *,
    max_iter: int = 50,
    tol: float = 1e-8,
) -> MedianPolishResult:
    """Tukey's median polish of a 2-D matrix.

    Alternately sweeps row medians and column medians out of the residual
    matrix until the fitted effects stop changing.  ``nan`` entries are
    ignored by every median.
    """
    data = np.asarray(matrix, dtype=float)
    if data.ndim != 2:
        raise ValueError("median_polish expects a 2-D matrix")
    residuals = data.copy()
    rows, cols = data.shape
    row_effects = np.zeros(rows)
    col_effects = np.zeros(cols)
    overall = 0.0
    converged = False
    iterations = 0

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        for iterations in range(1, max_iter + 1):
            row_med = np.nanmedian(residuals, axis=1)
            row_med = np.nan_to_num(row_med, nan=0.0)
            residuals -= row_med[:, None]
            row_effects += row_med
            delta_overall = float(np.nanmedian(col_effects))
            col_effects -= delta_overall
            overall += delta_overall

            col_med = np.nanmedian(residuals, axis=0)
            col_med = np.nan_to_num(col_med, nan=0.0)
            residuals -= col_med[None, :]
            col_effects += col_med
            delta_row = float(np.nanmedian(row_effects))
            row_effects -= delta_row
            overall += delta_row

            if max(np.max(np.abs(row_med)), np.max(np.abs(col_med))) < tol:
                converged = True
                break

    return MedianPolishResult(
        overall=overall,
        row_effects=row_effects,
        col_effects=col_effects,
        residuals=residuals,
        iterations=iterations,
        converged=converged,
    )


def correct_positional_effects(
    plate: Plate,
    *,
    sample_wells_only: bool = True,
) -> tuple[Plate, MedianPolishResult]:
    """Remove additive row/column artefacts, keeping the plate's overall level.

    The corrected matrix is ``overall + residual``, so the plate keeps its
    original scale while row and column trends are swept out.  By default the
    row/column effects are estimated from the sample wells alone and applied
    only to those wells, so that control wells - which are deliberately at a
    different level - neither distort nor absorb the correction.
    """
    fit_matrix = plate.values
    mask = None
    if sample_wells_only:
        mask = plate.mask_of_type("sample")
        if mask.any():
            fit_matrix = np.where(mask, plate.values, np.nan)
        else:
            mask = None
    polish = median_polish(fit_matrix)
    corrected = polish.overall + polish.residuals
    if mask is not None:
        corrected = np.where(mask, corrected, plate.values)
    return plate.with_values(corrected), polish


def b_score(plate: Plate) -> tuple[Plate, MedianPolishResult]:
    """B-score style transform: median-polish residuals divided by their MAD.

    Follows the approach of Brideau et al. (2003): remove additive row and
    column effects, then scale the residuals by the median absolute deviation
    of the plate residuals.
    """
    polish = median_polish(plate.values)
    residuals = polish.residuals
    finite = residuals[np.isfinite(residuals)]
    mad = float(np.median(np.abs(finite - np.median(finite)))) if finite.size else 0.0
    if mad == 0.0:
        scaled = np.zeros_like(residuals)
    else:
        scaled = residuals / (1.4826 * mad)
    return plate.with_values(scaled), polish


@dataclass
class EdgeEffectResult:
    """Outcome of the edge-versus-interior comparison."""

    n_edge: int
    n_interior: int
    median_edge: float
    median_interior: float
    median_shift: float
    u_statistic: float
    p_value: float
    alpha: float
    depth: int

    @property
    def detected(self) -> bool:
        return bool(np.isfinite(self.p_value) and self.p_value < self.alpha)

    def to_dict(self) -> dict[str, object]:
        return {
            "n_edge": self.n_edge,
            "n_interior": self.n_interior,
            "median_edge": self.median_edge,
            "median_interior": self.median_interior,
            "median_shift": self.median_shift,
            "u_statistic": self.u_statistic,
            "p_value": self.p_value,
            "alpha": self.alpha,
            "depth": self.depth,
            "edge_effect_detected": self.detected,
        }


def detect_edge_effect(
    plate: Plate,
    *,
    depth: int = 1,
    alpha: float = 0.01,
    sample_wells_only: bool = True,
) -> EdgeEffectResult:
    """Test whether border wells differ systematically from interior wells.

    Uses the two-sided Mann-Whitney U rank test, which makes no normality
    assumption and tolerates the skewed activity distribution typical of a
    screening plate.
    """
    edge_mask = plate.plate_format.edge_mask(depth)
    usable = np.isfinite(plate.values)
    if sample_wells_only:
        sample_mask = plate.mask_of_type("sample")
        if sample_mask.any():
            usable &= sample_mask
    edge = plate.values[edge_mask & usable]
    interior = plate.values[(~edge_mask) & usable]
    if edge.size < 3 or interior.size < 3:
        return EdgeEffectResult(
            int(edge.size),
            int(interior.size),
            float("nan"),
            float("nan"),
            float("nan"),
            float("nan"),
            float("nan"),
            alpha,
            depth,
        )
    test = stats.mannwhitneyu(edge, interior, alternative="two-sided")
    med_edge = float(np.median(edge))
    med_interior = float(np.median(interior))
    return EdgeEffectResult(
        n_edge=int(edge.size),
        n_interior=int(interior.size),
        median_edge=med_edge,
        median_interior=med_interior,
        median_shift=med_edge - med_interior,
        u_statistic=float(test.statistic),
        p_value=float(test.pvalue),
        alpha=alpha,
        depth=depth,
    )

"""Four-parameter Hill (logistic) concentration-response fitting.

The model fitted is the four-parameter logistic commonly used for
concentration-response analysis, written in log10 concentration space::

    y = bottom + (top - bottom) / (1 + 10 ** ((log10_ec50 - x) * hill))

This is the Hill equation (Hill, 1910) in its four-parameter form; the
log-space parameterisation and the use of the fitted-parameter covariance for
confidence intervals follow standard non-linear regression practice as
described in the NIH/NCATS *Assay Guidance Manual*.  Fitting uses
``scipy.optimize.curve_fit`` (Levenberg-Marquardt / trust-region least
squares).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence

import numpy as np
from scipy import stats
from scipy.optimize import curve_fit


class FitError(RuntimeError):
    """Raised when a concentration-response curve cannot be fitted."""


def hill_4pl(
    log_concentration: np.ndarray,
    bottom: float,
    top: float,
    log_ec50: float,
    hill: float,
) -> np.ndarray:
    """Four-parameter logistic evaluated at log10 concentration."""
    exponent = np.clip((log_ec50 - np.asarray(log_concentration, float)) * hill, -50, 50)
    return bottom + (top - bottom) / (1.0 + np.power(10.0, exponent))


@dataclass
class CurveFit:
    """Result of a four-parameter logistic fit."""

    bottom: float
    top: float
    ec50: float
    log_ec50: float
    hill: float
    ec50_ci: tuple[float, float]
    hill_ci: tuple[float, float]
    r_squared: float
    rmse: float
    n_points: int
    standard_errors: tuple[float, float, float, float]
    converged: bool

    @property
    def ic50(self) -> float:
        """Alias for :attr:`ec50`; identical quantity for an inhibition curve."""
        return self.ec50

    def predict(self, concentration: Sequence[float] | np.ndarray) -> np.ndarray:
        conc = np.asarray(concentration, dtype=float)
        return hill_4pl(np.log10(conc), self.bottom, self.top, self.log_ec50, self.hill)

    def to_dict(self) -> dict[str, object]:
        return {
            "bottom": self.bottom,
            "top": self.top,
            "ec50": self.ec50,
            "log_ec50": self.log_ec50,
            "hill": self.hill,
            "ec50_ci_low": self.ec50_ci[0],
            "ec50_ci_high": self.ec50_ci[1],
            "hill_ci_low": self.hill_ci[0],
            "hill_ci_high": self.hill_ci[1],
            "r_squared": self.r_squared,
            "rmse": self.rmse,
            "n_points": self.n_points,
            "converged": self.converged,
        }


def _initial_guess(
    log_conc: np.ndarray, response: np.ndarray
) -> tuple[float, float, float, float]:
    order = np.argsort(log_conc)
    lo = float(np.median(response[order][: max(1, len(order) // 4)]))
    hi = float(np.median(response[order][-max(1, len(order) // 4) :]))
    bottom, top = (lo, hi)
    midpoint = (bottom + top) / 2.0
    idx = int(np.argmin(np.abs(response - midpoint)))
    log_ec50 = float(log_conc[idx])
    hill = 1.0 if top >= bottom else -1.0
    return bottom, top, log_ec50, hill


def fit_dose_response(
    concentrations: Sequence[float] | np.ndarray,
    responses: Sequence[float] | np.ndarray,
    *,
    confidence: float = 0.95,
    max_iter: int = 20000,
) -> CurveFit:
    """Fit the four-parameter logistic and return EC50/IC50 with intervals.

    ``concentrations`` must be strictly positive (molar, micromolar - any
    consistent unit; the returned EC50 is in the same unit).  Confidence
    intervals come from the asymptotic parameter covariance and a Student *t*
    quantile with ``n - 4`` degrees of freedom; the EC50 interval is computed
    on the log10 scale and back-transformed, which keeps it positive and
    asymmetric as expected for a potency estimate.
    """
    conc = np.asarray(concentrations, dtype=float).ravel()
    resp = np.asarray(responses, dtype=float).ravel()
    if conc.shape != resp.shape:
        raise FitError("concentrations and responses must have the same length")
    ok = np.isfinite(conc) & np.isfinite(resp) & (conc > 0)
    conc, resp = conc[ok], resp[ok]
    if conc.size < 4:
        raise FitError("at least four positive, finite points are required")
    if np.unique(conc).size < 4:
        raise FitError("at least four distinct concentrations are required")

    log_conc = np.log10(conc)
    p0 = _initial_guess(log_conc, resp)
    span = float(np.max(resp) - np.min(resp)) or 1.0
    bounds = (
        [np.min(resp) - 5 * span, np.min(resp) - 5 * span, log_conc.min() - 3.0, -10.0],
        [np.max(resp) + 5 * span, np.max(resp) + 5 * span, log_conc.max() + 3.0, 10.0],
    )
    try:
        popt, pcov = curve_fit(
            hill_4pl,
            log_conc,
            resp,
            p0=p0,
            bounds=bounds,
            maxfev=max_iter,
        )
    except (RuntimeError, ValueError) as exc:  # pragma: no cover - rare
        raise FitError(f"curve fitting failed: {exc}") from exc

    bottom, top, log_ec50, hill = (float(v) for v in popt)
    predicted = hill_4pl(log_conc, *popt)
    residuals = resp - predicted
    ss_res = float(np.sum(residuals**2))
    ss_tot = float(np.sum((resp - np.mean(resp)) ** 2))
    r_squared = 1.0 - ss_res / ss_tot if ss_tot > 0 else float("nan")
    dof = max(conc.size - 4, 1)
    rmse = float(np.sqrt(ss_res / dof))

    with np.errstate(invalid="ignore"):
        errs = np.sqrt(np.diag(pcov))
    errs = np.where(np.isfinite(errs), errs, np.nan)
    tcrit = float(stats.t.ppf(0.5 + confidence / 2.0, dof))

    if np.isfinite(errs[2]):
        ec50_ci = (
            float(10.0 ** (log_ec50 - tcrit * errs[2])),
            float(10.0 ** (log_ec50 + tcrit * errs[2])),
        )
    else:
        ec50_ci = (float("nan"), float("nan"))
    if np.isfinite(errs[3]):
        hill_ci = (float(hill - tcrit * errs[3]), float(hill + tcrit * errs[3]))
    else:
        hill_ci = (float("nan"), float("nan"))

    return CurveFit(
        bottom=bottom,
        top=top,
        ec50=float(10.0**log_ec50),
        log_ec50=log_ec50,
        hill=hill,
        ec50_ci=ec50_ci,
        hill_ci=hill_ci,
        r_squared=r_squared,
        rmse=rmse,
        n_points=int(conc.size),
        standard_errors=tuple(float(e) for e in errs),  # type: ignore[arg-type]
        converged=bool(np.all(np.isfinite(popt))),
    )


@dataclass
class DoseResponseSeries:
    """One compound's concentration-response series."""

    compound_id: str
    concentrations: np.ndarray
    responses: np.ndarray

    def fit(self, **kwargs: object) -> CurveFit:
        return fit_dose_response(self.concentrations, self.responses, **kwargs)  # type: ignore[arg-type]


def fit_series(series: Sequence[DoseResponseSeries]) -> dict[str, CurveFit]:
    """Fit a collection of series, skipping those that cannot be fitted."""
    out: dict[str, CurveFit] = {}
    for item in series:
        try:
            out[item.compound_id] = item.fit()
        except FitError:
            continue
    return out


def quality_flag(fit: CurveFit, *, min_r_squared: float = 0.9) -> str:
    """Coarse curve-quality label used in the demo report."""
    if not fit.converged or not np.isfinite(fit.r_squared):
        return "unfittable"
    if fit.r_squared < min_r_squared:
        return "poor_fit"
    low, high = fit.ec50_ci
    if np.isfinite(low) and np.isfinite(high) and low > 0 and high / low > 10.0:
        return "wide_interval"
    return "acceptable"

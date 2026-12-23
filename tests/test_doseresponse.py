import numpy as np
import pytest

from htslab.doseresponse import (
    DoseResponseSeries,
    FitError,
    fit_dose_response,
    fit_series,
    hill_4pl,
    quality_flag,
)


def _simulate(ic50: float, hill: float = 1.0, noise: float = 0.0, seed: int = 0):
    rng = np.random.default_rng(seed)
    conc = 100.0 / (3.0 ** np.arange(10))
    resp = 100.0 / (1.0 + (ic50 / conc) ** hill)
    if noise:
        resp = resp + rng.normal(0.0, noise, resp.shape)
    return conc, resp


def test_hill_model_is_symmetric_about_the_ec50():
    y = hill_4pl(np.log10(np.array([1.0])), 0.0, 100.0, 0.0, 1.0)
    assert y[0] == pytest.approx(50.0)


def test_fit_recovers_known_ic50_from_noiseless_data():
    conc, resp = _simulate(ic50=2.5, hill=1.2)
    fit = fit_dose_response(conc, resp)
    assert fit.ec50 == pytest.approx(2.5, rel=0.02)
    assert fit.hill == pytest.approx(1.2, rel=0.05)
    assert fit.top == pytest.approx(100.0, abs=1.0)
    assert fit.bottom == pytest.approx(0.0, abs=1.0)
    assert fit.r_squared > 0.999
    assert fit.ic50 == fit.ec50


def test_fit_recovers_known_ic50_under_noise_and_ci_covers_truth():
    conc, resp = _simulate(ic50=0.8, hill=1.0, noise=3.0, seed=42)
    fit = fit_dose_response(conc, resp)
    assert fit.ec50 == pytest.approx(0.8, rel=0.25)
    low, high = fit.ec50_ci
    assert low < 0.8 < high
    assert low < fit.ec50 < high
    assert fit.r_squared > 0.95
    assert quality_flag(fit) == "acceptable"


def test_fit_handles_a_steep_curve():
    conc, resp = _simulate(ic50=10.0, hill=3.0)
    fit = fit_dose_response(conc, resp)
    assert fit.ec50 == pytest.approx(10.0, rel=0.05)
    assert fit.hill == pytest.approx(3.0, rel=0.1)


def test_predict_reproduces_the_fitted_curve():
    conc, resp = _simulate(ic50=5.0)
    fit = fit_dose_response(conc, resp)
    assert np.allclose(fit.predict(conc), resp, atol=0.5)


def test_too_few_points_raise():
    with pytest.raises(FitError):
        fit_dose_response([1.0, 2.0, 3.0], [10.0, 20.0, 30.0])
    with pytest.raises(FitError):
        fit_dose_response([1.0, 1.0, 1.0, 1.0], [1.0, 2.0, 3.0, 4.0])
    with pytest.raises(FitError):
        fit_dose_response([1.0, 2.0], [1.0, 2.0, 3.0])


def test_non_positive_concentrations_are_dropped():
    conc, resp = _simulate(ic50=1.0)
    conc = np.concatenate([conc, [0.0, -1.0]])
    resp = np.concatenate([resp, [0.0, 0.0]])
    fit = fit_dose_response(conc, resp)
    assert fit.n_points == 10
    assert fit.ec50 == pytest.approx(1.0, rel=0.05)


def test_fit_series_skips_unfittable_compounds():
    good = DoseResponseSeries("GOOD", *_simulate(ic50=3.0))
    bad = DoseResponseSeries("BAD", np.array([1.0, 2.0, 3.0]), np.array([1.0, 2.0, 3.0]))
    fits = fit_series([good, bad])
    assert set(fits) == {"GOOD"}
    assert fits["GOOD"].ec50 == pytest.approx(3.0, rel=0.05)


def test_quality_flag_marks_poor_fits():
    rng = np.random.default_rng(1)
    conc = 100.0 / (3.0 ** np.arange(10))
    fit = fit_dose_response(conc, rng.normal(50.0, 30.0, 10))
    assert quality_flag(fit) in {"poor_fit", "wide_interval", "unfittable"}

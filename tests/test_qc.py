import numpy as np
import pytest

from htslab.plates import Plate, PlateFormat, WellAnnotation
from htslab.qc import (
    assess_plate,
    coefficient_of_variation,
    control_separation,
    signal_to_background,
    signal_window,
    ssmd,
    z_factor,
    z_prime_factor,
    QCThresholds,
)


def test_z_prime_is_one_for_zero_variance_separated_controls():
    positive = [100.0] * 8
    negative = [10.0] * 8
    assert z_prime_factor(positive, negative) == pytest.approx(1.0, abs=1e-12)


def test_z_prime_matches_hand_computation():
    # sd (ddof=1) of [9, 10, 11] is exactly 1.0 for both populations.
    positive = [99.0, 100.0, 101.0]
    negative = [9.0, 10.0, 11.0]
    # 1 - 3 * (1 + 1) / |100 - 10| = 1 - 6/90
    assert z_prime_factor(positive, negative) == pytest.approx(1.0 - 6.0 / 90.0)


def test_z_prime_is_negative_for_overlapping_controls():
    rng = np.random.default_rng(7)
    positive = rng.normal(100.0, 25.0, 64)
    negative = rng.normal(95.0, 25.0, 64)
    assert z_prime_factor(positive, negative) < 0.0


def test_z_prime_is_minus_infinity_when_means_coincide():
    assert z_prime_factor([1.0, 2.0, 3.0], [2.0, 2.5, 1.5]) == float("-inf")


def test_z_factor_uses_sample_field():
    samples = [50.0, 51.0, 49.0, 50.0]
    reference = [10.0, 10.0, 10.0, 10.0]
    assert z_factor(samples, reference) == pytest.approx(
        z_prime_factor(samples, reference)
    )


def test_coefficient_of_variation_hand_computed():
    # mean 10, sample sd (ddof=1) of [8, 10, 12] = 2 -> 20 %
    assert coefficient_of_variation([8.0, 10.0, 12.0]) == pytest.approx(20.0)
    assert np.isnan(coefficient_of_variation([5.0]))


def test_signal_window_hand_computed():
    high = [99.0, 100.0, 101.0]  # sd 1.0
    low = [9.0, 10.0, 11.0]  # sd 1.0
    # (90 - 3 * 2) / 1 = 84
    assert signal_window(high, low) == pytest.approx(84.0)
    assert signal_to_background(high, low) == pytest.approx(10.0)


def test_ssmd_hand_computed():
    high = [99.0, 100.0, 101.0]
    low = [9.0, 10.0, 11.0]
    assert ssmd(high, low) == pytest.approx(90.0 / np.sqrt(2.0))


def test_control_separation_detects_difference():
    rng = np.random.default_rng(3)
    sep = control_separation(rng.normal(100, 2, 32), rng.normal(10, 2, 32))
    assert sep.p_value < 1e-10
    assert sep.mean_difference == pytest.approx(90.0, abs=2.0)
    assert (sep.n_positive, sep.n_negative) == (32, 32)


def _plate_with_controls(signal_pos: float, signal_neg: float, noise: float, seed: int):
    rng = np.random.default_rng(seed)
    fmt = PlateFormat(96)
    values = rng.normal(signal_pos, noise, (fmt.rows, fmt.cols))
    annotations = {}
    for r in range(fmt.rows):
        for c in range(fmt.cols):
            well = fmt.well_id(r, c)
            if c == 0:
                annotations[well] = WellAnnotation(well, control_type="negative")
                values[r, c] = rng.normal(signal_neg, noise)
            elif c == 11:
                annotations[well] = WellAnnotation(well, control_type="positive")
            else:
                annotations[well] = WellAnnotation(well, f"C-{r}-{c}", 10.0, "sample")
    return Plate("QC-1", fmt, values, annotations)


def test_assess_plate_gates_good_and_bad_assays():
    good = _plate_with_controls(100.0, 10.0, 1.0, seed=11)
    qc_good = assess_plate(good)
    assert qc_good.n_positive == 8 and qc_good.n_negative == 8
    assert qc_good.z_prime > 0.8
    assert qc_good.passed
    assert qc_good.failures == []

    bad = _plate_with_controls(100.0, 90.0, 20.0, seed=12)
    qc_bad = assess_plate(bad)
    assert qc_bad.z_prime < 0.5
    assert not qc_bad.passed
    assert any("z_prime" in f for f in qc_bad.failures)


def test_thresholds_are_respected():
    plate = _plate_with_controls(100.0, 10.0, 1.0, seed=13)
    strict = assess_plate(plate, QCThresholds(min_z_prime=0.99))
    assert not strict.passed
    assert strict.to_dict()["plate_id"] == "QC-1"

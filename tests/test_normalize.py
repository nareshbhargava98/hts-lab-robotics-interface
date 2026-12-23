import numpy as np
import pytest

from htslab.normalize import (
    correct_positional_effects,
    b_score,
    detect_edge_effect,
    median_polish,
    percent_inhibition,
    percent_of_control,
    robust_plate_normalise,
)
from htslab.plates import Plate, PlateFormat, WellAnnotation


def _annotated_plate(values: np.ndarray, plate_id: str = "N1") -> Plate:
    fmt = PlateFormat.from_shape(*values.shape)
    annotations = {}
    for r in range(fmt.rows):
        for c in range(fmt.cols):
            well = fmt.well_id(r, c)
            if c == 0:
                kind, compound = "negative", ""
            elif c == fmt.cols - 1:
                kind, compound = "positive", ""
            else:
                kind, compound = "sample", f"C{r:02d}{c:02d}"
            annotations[well] = WellAnnotation(well, compound, 10.0, kind)
    return Plate(plate_id, fmt, values, annotations)


def test_median_polish_removes_injected_row_effect():
    rng = np.random.default_rng(5)
    base = rng.normal(100.0, 0.3, (8, 12))
    row_effect = np.array([0.0, 5.0, 10.0, -5.0, 0.0, 2.0, -8.0, 4.0])
    observed = base + row_effect[:, None]

    polish = median_polish(observed)
    recovered = polish.row_effects - np.median(polish.row_effects)
    expected = row_effect - np.median(row_effect)
    assert np.allclose(recovered, expected, atol=0.6)
    # residual row medians are swept to ~0
    assert np.max(np.abs(np.median(polish.residuals, axis=1))) < 1e-6


def test_median_polish_removes_injected_column_effect():
    rng = np.random.default_rng(6)
    col_effect = np.linspace(-6.0, 6.0, 12)
    observed = rng.normal(50.0, 0.5, (8, 12)) + col_effect[None, :]
    polish = median_polish(observed)
    recovered = polish.col_effects - np.median(polish.col_effects)
    expected = col_effect - np.median(col_effect)
    assert np.allclose(recovered, expected, atol=0.6)
    assert polish.converged


def test_correct_positional_effects_shrinks_row_spread_of_samples():
    rng = np.random.default_rng(8)
    values = rng.normal(100.0, 1.0, (8, 12)) + np.arange(8)[:, None] * 6.0
    plate = _annotated_plate(values)
    corrected, polish = correct_positional_effects(plate)

    sample_mask = plate.mask_of_type("sample")
    before = np.array(
        [np.median(values[r][sample_mask[r]]) for r in range(8)]
    )
    after = np.array(
        [np.median(corrected.values[r][sample_mask[r]]) for r in range(8)]
    )
    assert np.ptp(after) < 0.05 * np.ptp(before)
    assert polish.max_abs_row_effect > 10.0
    # control wells are untouched by the correction
    assert corrected.value("A01") == pytest.approx(plate.value("A01"))


def test_percent_of_control_and_inhibition_are_complementary():
    values = np.zeros((8, 12))
    values[:, 0] = 1000.0  # negative control (low)
    values[:, -1] = 11000.0  # positive control (high)
    values[:, 1:-1] = 6000.0  # samples exactly halfway
    plate = _annotated_plate(values)

    poc = percent_of_control(plate)
    inh = percent_inhibition(plate)
    assert poc.plate.value("C05") == pytest.approx(50.0)
    assert inh.plate.value("C05") == pytest.approx(50.0)
    assert poc.plate.value("A01") == pytest.approx(0.0)
    assert poc.plate.value("A12") == pytest.approx(100.0)
    assert inh.plate.value("A12") == pytest.approx(0.0)
    assert np.allclose(poc.plate.values + inh.plate.values, 100.0)


def test_identical_controls_raise():
    values = np.full((8, 12), 500.0)
    plate = _annotated_plate(values)
    with pytest.raises(ValueError):
        percent_of_control(plate)


def test_robust_plate_normalise_centres_on_sample_median():
    rng = np.random.default_rng(9)
    values = rng.normal(2000.0, 10.0, (8, 12))
    plate = _annotated_plate(values)
    result = robust_plate_normalise(plate)
    sample_mask = plate.mask_of_type("sample")
    assert np.median(result.plate.values[sample_mask]) == pytest.approx(100.0)


def test_edge_effect_detected_then_removed_by_correction():
    rng = np.random.default_rng(10)
    values = rng.normal(100.0, 2.0, (16, 24))
    fmt = PlateFormat(384)
    values[fmt.edge_mask(1)] += 25.0
    plate = _annotated_plate(values, "EDGE")

    raw = detect_edge_effect(plate)
    assert raw.detected
    assert raw.median_shift > 15.0

    corrected, _ = correct_positional_effects(plate)
    after = detect_edge_effect(corrected)
    assert after.p_value > raw.p_value
    assert abs(after.median_shift) < abs(raw.median_shift)


def test_no_edge_effect_on_clean_plate():
    rng = np.random.default_rng(11)
    plate = _annotated_plate(rng.normal(100.0, 2.0, (16, 24)), "CLEAN")
    assert not detect_edge_effect(plate).detected


def test_b_score_scales_residuals_to_robust_units():
    rng = np.random.default_rng(12)
    values = rng.normal(100.0, 5.0, (8, 12))
    values[2, 4] = 250.0
    plate = _annotated_plate(values)
    scored, _ = b_score(plate)
    assert scored.value("C05") > 5.0
    finite = scored.values[np.isfinite(scored.values)]
    assert abs(np.median(finite)) < 0.5

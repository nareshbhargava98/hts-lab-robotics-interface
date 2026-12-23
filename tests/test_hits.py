import numpy as np
import pytest

from htslab.hits import (
    HitCall,
    HitCriteria,
    call_hits,
    confirmed_hits,
    mad,
    replicate_concordance,
    robust_zscores,
)
from htslab.plates import Plate, PlateFormat, WellAnnotation


def test_mad_hand_computed():
    values = [1.0, 2.0, 3.0, 4.0, 100.0]
    # median 3, absolute deviations [2, 1, 0, 1, 97] -> median 1
    assert mad(values, scale=1.0) == pytest.approx(1.0)
    assert mad(values) == pytest.approx(1.4826)


def test_robust_zscore_hand_computed():
    values = np.array([1.0, 2.0, 3.0, 4.0, 5.0])
    # median 3, MAD 1 -> scaled 1.4826
    z = robust_zscores(values)
    assert z[2] == pytest.approx(0.0)
    assert z[4] == pytest.approx(2.0 / 1.4826)


def test_robust_zscore_is_insensitive_to_a_few_outliers():
    base = np.concatenate([np.zeros(100), np.array([1000.0, 2000.0])])
    z = robust_zscores(base)
    assert np.isnan(z).all()  # MAD is exactly zero here

    noisy = np.concatenate([np.linspace(-1, 1, 100), np.array([50.0])])
    z = robust_zscores(noisy)
    assert z[-1] > 50.0


def _plate_with_spikes(spikes: dict[str, float], seed: int = 1) -> Plate:
    rng = np.random.default_rng(seed)
    fmt = PlateFormat(96)
    values = rng.normal(0.0, 1.0, (fmt.rows, fmt.cols))
    annotations = {}
    for r in range(fmt.rows):
        for c in range(fmt.cols):
            well = fmt.well_id(r, c)
            annotations[well] = WellAnnotation(well, f"CMPD-{r:02d}{c:02d}", 10.0, "sample")
    plate = Plate("HIT", fmt, values, annotations)
    for well, value in spikes.items():
        r, c = fmt.coordinates(well)
        plate.values[r, c] = value
    return plate


def test_call_hits_flags_only_the_spiked_wells():
    plate = _plate_with_spikes({"B03": 40.0, "F09": -40.0})
    calls = {c.well: c for c in call_hits(plate, HitCriteria(z_threshold=3.0))}
    assert calls["B03"].is_hit and calls["B03"].direction == "up"
    assert calls["F09"].is_hit and calls["F09"].direction == "down"
    assert sum(c.is_hit for c in calls.values()) <= 4
    assert calls["B03"].compound_id == "CMPD-0102"


def test_direction_filter_restricts_calls():
    plate = _plate_with_spikes({"B03": 40.0, "F09": -40.0})
    up_only = {c.well: c for c in call_hits(plate, HitCriteria(direction="up"))}
    assert up_only["B03"].is_hit
    assert not up_only["F09"].is_hit


def test_min_activity_filter_suppresses_small_effects():
    plate = _plate_with_spikes({"B03": 8.0})
    assert call_hits(plate, HitCriteria(z_threshold=3.0))[0] is not None
    strict = {
        c.well: c
        for c in call_hits(plate, HitCriteria(z_threshold=3.0, min_activity=20.0))
    }
    assert not strict["B03"].is_hit


def test_invalid_criteria_rejected():
    with pytest.raises(ValueError):
        HitCriteria(direction="sideways")
    with pytest.raises(ValueError):
        HitCriteria(z_threshold=0.0)


def _calls(mapping: dict[str, tuple[float, bool]]) -> list[HitCall]:
    return [
        HitCall("P", f"A{i + 1:02d}", cid, value, 0.0, "up" if hit else "none", hit)
        for i, (cid, (value, hit)) in enumerate(mapping.items())
    ]


def test_replicate_concordance_counts_and_correlates():
    a = _calls({"C1": (90.0, True), "C2": (80.0, True), "C3": (5.0, False), "C4": (1.0, False)})
    b = _calls({"C1": (88.0, True), "C2": (10.0, False), "C3": (6.0, False), "C4": (2.0, False)})
    conc = replicate_concordance(a, b)
    assert conc.n_compounds == 4
    assert (conc.n_hits_a, conc.n_hits_b, conc.n_hits_both) == (2, 1, 1)
    assert conc.jaccard == pytest.approx(0.5)
    assert conc.pearson_r > 0.5
    assert confirmed_hits(a, b) == ["C1"]


def test_concordance_without_shared_compounds():
    conc = replicate_concordance(_calls({"X": (1.0, False)}), _calls({"Y": (1.0, False)}))
    assert conc.n_compounds == 0
    assert np.isnan(conc.jaccard)

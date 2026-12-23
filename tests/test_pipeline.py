import json

import numpy as np
import pytest

from htslab.cli import main, render_report
from htslab.pipeline import (
    cherry_pick_from_screen,
    load_dose_response,
    run_screen,
    write_report_json,
)
from htslab.simulate import (
    DoseResponseConfig,
    SimulationConfig,
    simulate_dose_response,
    simulate_screen,
    write_dataset,
)
from htslab.doseresponse import fit_dose_response


def test_simulation_is_deterministic_for_a_fixed_seed():
    a = simulate_screen(SimulationConfig(seed=7, n_plates=1, n_replicates=1))
    b = simulate_screen(SimulationConfig(seed=7, n_plates=1, n_replicates=1))
    c = simulate_screen(SimulationConfig(seed=8, n_plates=1, n_replicates=1))
    assert np.array_equal(a[0].values, b[0].values)
    assert not np.array_equal(a[0].values, c[0].values)


def test_simulated_plate_has_expected_control_layout():
    plate = simulate_screen(SimulationConfig(n_plates=1, n_replicates=1))[0]
    assert len(plate.wells_of_type("negative")) == 32
    assert len(plate.wells_of_type("positive")) == 32
    assert len(plate.sample_wells()) == 384 - 64
    assert np.median(plate.control_values("positive")) > np.median(
        plate.control_values("negative")
    )


def test_simulated_dose_response_recovers_its_own_ic50():
    records = simulate_dose_response(
        DoseResponseConfig(seed=3, n_compounds=1, n_replicates=1, noise_sd=0.0)
    )
    conc = np.array([r["concentration_um"] for r in records], dtype=float)
    resp = np.array([r["percent_inhibition"] for r in records], dtype=float)
    truth = float(records[0]["true_ic50_um"])
    fit = fit_dose_response(conc, resp)
    assert fit.ec50 == pytest.approx(truth, rel=0.05)


def test_end_to_end_screen(tmp_path):
    paths = write_dataset(
        tmp_path,
        screen_config=SimulationConfig(seed=99, row_gradient=0.2, edge_shift=0.12),
        drc_config=DoseResponseConfig(seed=100, n_compounds=2),
    )
    screen = run_screen(
        paths["plate_readings"],
        paths["plate_map"],
        dose_response_csv=paths["dose_response"],
    )
    assert len(screen.plates) == 4
    for result in screen.plates:
        assert result.qc.z_prime > 0.3
        assert result.qc.n_positive == 32
        # the injected artefact is visible before correction and gone after it
        if result.plate_id.startswith("SYN-PLATE-02"):
            assert result.edge_before.detected
            assert not result.edge_after.detected
        assert 0 < result.n_hits < 60

    assert len(screen.concordance) == 2
    for conc in screen.concordance.values():
        assert conc.n_compounds == 320
        assert conc.pearson_r > 0.3
    assert any(screen.confirmed.values())
    assert len(screen.curves) == 2

    report = write_report_json(screen, tmp_path / "out" / "report.json")
    data = json.loads(report.read_text(encoding="utf-8"))
    assert len(data["plates"]) == 4
    assert "replicate_concordance" in data

    text = render_report(screen)
    assert "PLATE QUALITY CONTROL" in text
    assert "SYN-PLATE-01-R1" in text


def test_cherry_pick_from_screen_is_valid(tmp_path):
    paths = write_dataset(tmp_path, screen_config=SimulationConfig(seed=5))
    screen = run_screen(paths["plate_readings"], paths["plate_map"])
    worklist = cherry_pick_from_screen(screen)
    assert worklist.transfers
    assert worklist.validate() == []
    assert len({t.destination_well for t in worklist.transfers}) == len(
        worklist.transfers
    )


def test_load_dose_response_groups_by_compound(tmp_path):
    paths = write_dataset(
        tmp_path, drc_config=DoseResponseConfig(n_compounds=3, n_concentrations=8)
    )
    grouped = load_dose_response(paths["dose_response"])
    assert len(grouped) == 3
    first = grouped["SYN-DRC-01"]
    assert first["concentration_um"].size == 16
    assert np.unique(first["true_ic50_um"]).size == 1


def test_cli_demo_writes_outputs(tmp_path, capsys):
    data_dir = tmp_path / "data"
    out_dir = tmp_path / "out"
    code = main(["demo", "--data-dir", str(data_dir), "--out", str(out_dir)])
    assert code == 0
    captured = capsys.readouterr().out
    assert "SCREENING ANALYSIS REPORT" in captured
    assert "CONCENTRATION-RESPONSE" in captured
    assert (out_dir / "screen_report.json").exists()
    assert (out_dir / "cherry_pick.csv").exists()
    assert (out_dir / "cherry_pick_protocol.json").exists()


def test_cli_worklist_command(tmp_path, capsys):
    code = main(["worklist", "--name", "t-dil", "--out", str(tmp_path), "--steps", "4"])
    assert code == 0
    assert "estimated tips" in capsys.readouterr().out
    assert (tmp_path / "t-dil.csv").exists()
    assert (tmp_path / "t-dil.json").exists()

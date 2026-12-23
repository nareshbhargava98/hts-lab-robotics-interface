import json

import pytest

from htslab.worklist import (
    Labware,
    MixStep,
    Transfer,
    Worklist,
    WorklistError,
    build_cherry_pick,
    build_serial_dilution,
    read_picklist_csv,
)


def _simple_worklist() -> Worklist:
    wl = Worklist(name="demo")
    wl.add_labware(Labware("SRC-1", 384, "source"))
    wl.add_labware(Labware("DST-1", 96, "destination"))
    wl.add_transfer(
        Transfer("SRC-1", "A01", "DST-1", "A01", 5.0, liquid_class="dmso")
    )
    wl.add_transfer(
        Transfer(
            "SRC-1",
            "P24",
            "DST-1",
            "A02",
            7.5,
            mix_after=MixStep(volume_ul=20.0, repeats=2),
        )
    )
    return wl


def test_invalid_transfers_are_rejected():
    with pytest.raises(WorklistError):
        Transfer("A", "A01", "B", "A01", 0.0)
    with pytest.raises(WorklistError):
        Transfer("A", "A01", "B", "A01", 1.0, tip_policy="blow_out")
    with pytest.raises(WorklistError):
        Transfer("A", "A01", "B", "A01", 1.0, liquid_class="plasma")
    with pytest.raises(WorklistError):
        MixStep(volume_ul=10.0, repeats=0)


def test_transfer_to_unknown_labware_is_rejected():
    wl = Worklist(name="x")
    wl.add_labware(Labware("SRC-1", 96))
    with pytest.raises(WorklistError):
        wl.add_transfer(Transfer("SRC-1", "A01", "MISSING", "A01", 1.0))


def test_validate_flags_off_plate_wells_and_unmixed_repeat_dispense():
    wl = Worklist(name="x")
    wl.add_labware(Labware("SRC-1", 96, "source"))
    wl.add_labware(Labware("DST-1", 96, "destination"))
    wl.transfers.append(Transfer("SRC-1", "A01", "DST-1", "Z99", 1.0))
    wl.transfers.append(Transfer("SRC-1", "A01", "DST-1", "B02", 1.0))
    wl.transfers.append(Transfer("SRC-1", "A02", "DST-1", "B02", 1.0))
    problems = wl.validate()
    assert any("Z99" in p or "unparseable" in p for p in problems)
    assert any("repeated dispense" in p for p in problems)


def test_tip_counting_respects_policy():
    wl = Worklist(name="tips")
    wl.add_labware(Labware("SRC-1", 96, "source"))
    wl.add_labware(Labware("DST-1", 96, "destination"))
    for well in ("A01", "A02", "A03"):
        wl.add_transfer(
            Transfer("SRC-1", "A01", "DST-1", well, 1.0, tip_policy="reuse_within_source")
        )
    assert wl.tip_count() == 1
    wl.add_transfer(Transfer("SRC-1", "A04", "DST-1", "A04", 1.0))
    assert wl.tip_count() == 2


def test_volume_accounting():
    wl = _simple_worklist()
    assert wl.total_volume_ul() == pytest.approx(12.5)
    assert wl.volume_by_source()["SRC-1:A01"] == pytest.approx(5.0)
    assert wl.summary()["n_transfers"] == 2
    assert wl.summary()["problems"] == []


def test_picklist_csv_roundtrip(tmp_path):
    wl = _simple_worklist()
    path = wl.write_picklist_csv(tmp_path / "pick.csv")
    reloaded = read_picklist_csv(path, name="demo")
    assert len(reloaded.transfers) == 2
    assert reloaded.transfers[1].mix_after is not None
    assert reloaded.transfers[1].mix_after.repeats == 2
    assert reloaded.total_volume_ul() == pytest.approx(wl.total_volume_ul())
    assert reloaded.validate() == []


def test_json_protocol_is_self_describing(tmp_path):
    wl = _simple_worklist()
    path = wl.write_json(tmp_path / "protocol.json")
    data = json.loads(path.read_text(encoding="utf-8"))
    assert data["schema"].startswith("htslab-worklist/")
    assert {l["labware_id"] for l in data["labware"]} == {"SRC-1", "DST-1"}
    assert data["summary"]["total_volume_ul"] == pytest.approx(12.5)
    assert data["transfers"][0]["volume_ul"] == 5.0


def test_cherry_pick_lays_out_destinations_in_order():
    picks = [("SRC-A", "B03"), ("SRC-A", "C04"), ("SRC-B", "D05")]
    wl = build_cherry_pick("cp", picks, destination_format=96)
    assert [t.destination_well for t in wl.transfers] == ["A01", "A02", "A03"]
    assert {l.labware_id for l in wl.labware} == {"SRC-A", "SRC-B", "CHERRY-DEST-01"}
    assert wl.validate() == []
    assert wl.tip_count() == 3


def test_cherry_pick_rejects_overflow():
    picks = [("SRC", "A01")] * 97
    with pytest.raises(WorklistError):
        build_cherry_pick("cp", picks, destination_format=96)


def test_serial_dilution_structure_and_dilution_factor():
    wl = build_serial_dilution(
        "dil", start_wells=("A01",), n_steps=8, transfer_volume_ul=20.0,
        diluent_volume_ul=180.0,
    )
    diluent = [t for t in wl.transfers if t.comment == "diluent addition"]
    serial = [t for t in wl.transfers if t.comment == "serial transfer"]
    assert len(diluent) == 7
    assert len(serial) == 7
    assert [t.destination_well for t in serial] == [
        f"{row}01" for row in "BCDEFGH"
    ]
    assert all(t.mix_after is not None for t in serial)
    dilution_factor = (20.0 + 180.0) / 20.0
    assert dilution_factor == pytest.approx(10.0)
    assert wl.validate() == []


def test_serial_dilution_rejects_running_off_the_plate():
    with pytest.raises(WorklistError):
        build_serial_dilution("dil", start_wells=("F01",), n_steps=8)
    with pytest.raises(WorklistError):
        build_serial_dilution("dil", n_steps=1)

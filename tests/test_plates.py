import numpy as np
import pytest

from htslab.plates import (
    Plate,
    PlateError,
    PlateFormat,
    WellAnnotation,
    merge_plate_map,
    read_plate_csv,
    read_plate_map_csv,
    row_index,
    row_label,
)


def test_row_labels_extend_past_z_for_1536_plates():
    assert row_label(0) == "A"
    assert row_label(25) == "Z"
    assert row_label(26) == "AA"
    assert row_label(31) == "AF"
    assert [row_index(row_label(i)) for i in range(32)] == list(range(32))


@pytest.mark.parametrize("n_wells,rows,cols", [(96, 8, 12), (384, 16, 24), (1536, 32, 48)])
def test_geometry_and_well_roundtrip(n_wells, rows, cols):
    fmt = PlateFormat(n_wells)
    assert (fmt.rows, fmt.cols) == (rows, cols)
    wells = list(fmt.iter_wells())
    assert len(wells) == n_wells
    assert wells[0] == "A01"
    assert fmt.coordinates(wells[-1]) == (rows - 1, cols - 1)
    for well in (wells[0], wells[n_wells // 3], wells[-1]):
        r, c = fmt.coordinates(well)
        assert fmt.well_id(r, c) == well


def test_unpadded_and_lowercase_wells_are_accepted():
    fmt = PlateFormat(96)
    assert fmt.coordinates("b7") == (1, 6)
    assert fmt.coordinates("B07") == (1, 6)
    assert fmt.well_id(1, 6) == "B07"


def test_out_of_range_wells_raise():
    fmt = PlateFormat(96)
    with pytest.raises(PlateError):
        fmt.coordinates("I01")
    with pytest.raises(PlateError):
        fmt.coordinates("A13")
    with pytest.raises(PlateError):
        PlateFormat(100)


def test_edge_mask_counts_border_wells():
    fmt = PlateFormat(96)
    mask = fmt.edge_mask(1)
    assert mask.sum() == 8 * 12 - 6 * 10
    assert mask[0, 0] and not mask[3, 5]
    assert fmt.edge_mask(2).sum() == 96 - 4 * 8


def test_read_plate_csv_infers_format_and_fills_missing(tmp_path):
    path = tmp_path / "readings.csv"
    lines = ["plate_id,well,value"]
    for row in "ABCDEFGH":
        for col in range(1, 13):
            if row == "H" and col == 12:
                continue  # deliberately missing well
            lines.append(f"P1,{row}{col:02d},{100 + col}")
    path.write_text("\n".join(lines), encoding="utf-8")

    plates = read_plate_csv(path)
    assert len(plates) == 1
    plate = plates[0]
    assert plate.plate_format.n_wells == 96
    assert plate.value("A05") == 105
    assert np.isnan(plate.value("H12"))


def test_plate_map_merge_canonicalises_wells_and_template(tmp_path):
    path = tmp_path / "map.csv"
    path.write_text(
        "plate_id,well,compound_id,concentration_um,control_type\n"
        "*,A1,,,negative\n"
        "*,A2,CMPD-1,10,sample\n"
        "*,B1,,,positive\n",
        encoding="utf-8",
    )
    plate = Plate("P9", PlateFormat(96), np.zeros((8, 12)))
    merge_plate_map([plate], read_plate_map_csv(path))

    assert plate.annotation("A01").control_type == "negative"
    assert plate.annotation("A02").compound_id == "CMPD-1"
    assert plate.annotation("A02").concentration_um == 10.0
    assert plate.wells_of_type("positive") == ["B01"]
    # unannotated wells fall back to a plain sample annotation
    assert plate.annotation("C05").control_type == "sample"


def test_invalid_control_type_rejected():
    with pytest.raises(PlateError):
        WellAnnotation(well="A01", control_type="reference")


def test_control_values_and_masks():
    plate = Plate("P1", PlateFormat(96), np.arange(96, dtype=float).reshape(8, 12))
    plate.annotations = {
        "A01": WellAnnotation("A01", control_type="negative"),
        "A02": WellAnnotation("A02", control_type="negative"),
        "H12": WellAnnotation("H12", control_type="positive"),
    }
    assert list(plate.control_values("negative")) == [0.0, 1.0]
    assert list(plate.control_values("positive")) == [95.0]
    assert plate.mask_of_type("negative").sum() == 2


def test_shape_mismatch_rejected():
    with pytest.raises(PlateError):
        Plate("P1", PlateFormat(96), np.zeros((16, 24)))

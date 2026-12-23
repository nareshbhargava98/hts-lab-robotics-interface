"""Plate geometry, well-identifier mapping and plate-map merging.

Supported microplate densities follow the common SBS/ANSI footprint layouts
used in high-throughput screening: 96 (8x12), 384 (16x24) and 1536 (32x48)
wells.  Only the row/column geometry is modelled here; no vendor-specific
file layout is assumed.
"""

from __future__ import annotations

import csv
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Iterator, Sequence

import numpy as np

#: Mapping of well count to (rows, columns).
PLATE_GEOMETRY: dict[int, tuple[int, int]] = {
    96: (8, 12),
    384: (16, 24),
    1536: (32, 48),
}

_WELL_RE = re.compile(r"^\s*([A-Za-z]{1,2})\s*0*(\d{1,2})\s*$")

CONTROL_TYPES = ("sample", "positive", "negative", "blank", "empty")


class PlateError(ValueError):
    """Raised when plate geometry, well identifiers or plate maps are invalid."""


def row_label(row_index: int) -> str:
    """Return the alphabetic row label for a zero-based row index.

    Rows 0-25 map to ``A``-``Z``; rows 26+ map to ``AA``, ``AB``, ... which is
    the convention used for 1536-well plates (32 rows -> ``A``..``AF``).
    """
    if row_index < 0:
        raise PlateError(f"row index must be non-negative, got {row_index}")
    if row_index < 26:
        return chr(ord("A") + row_index)
    first, second = divmod(row_index - 26, 26)
    if first >= 26:
        raise PlateError(f"row index {row_index} is out of supported range")
    return chr(ord("A") + first) + chr(ord("A") + second)


def row_index(label: str) -> int:
    """Return the zero-based row index for an alphabetic row label."""
    label = label.strip().upper()
    if not label or not label.isalpha() or len(label) > 2:
        raise PlateError(f"invalid row label: {label!r}")
    if len(label) == 1:
        return ord(label) - ord("A")
    return 26 + (ord(label[0]) - ord("A")) * 26 + (ord(label[1]) - ord("A"))


@dataclass(frozen=True)
class PlateFormat:
    """Geometry of a microplate."""

    n_wells: int

    def __post_init__(self) -> None:
        if self.n_wells not in PLATE_GEOMETRY:
            raise PlateError(
                f"unsupported plate density {self.n_wells}; "
                f"supported: {sorted(PLATE_GEOMETRY)}"
            )

    @property
    def rows(self) -> int:
        return PLATE_GEOMETRY[self.n_wells][0]

    @property
    def cols(self) -> int:
        return PLATE_GEOMETRY[self.n_wells][1]

    @classmethod
    def from_shape(cls, rows: int, cols: int) -> "PlateFormat":
        for n_wells, (r, c) in PLATE_GEOMETRY.items():
            if (r, c) == (rows, cols):
                return cls(n_wells)
        raise PlateError(f"no supported plate format with shape {rows}x{cols}")

    def well_id(self, row: int, col: int) -> str:
        """Convert zero-based ``(row, col)`` to a well identifier such as ``B07``."""
        if not (0 <= row < self.rows and 0 <= col < self.cols):
            raise PlateError(
                f"well ({row}, {col}) outside {self.rows}x{self.cols} plate"
            )
        width = 2 if self.cols < 100 else 3
        return f"{row_label(row)}{col + 1:0{width}d}"

    def coordinates(self, well: str) -> tuple[int, int]:
        """Convert a well identifier such as ``b7`` or ``B07`` to ``(row, col)``."""
        match = _WELL_RE.match(well)
        if match is None:
            raise PlateError(f"unparseable well identifier: {well!r}")
        row = row_index(match.group(1))
        col = int(match.group(2)) - 1
        if not (0 <= row < self.rows and 0 <= col < self.cols):
            raise PlateError(
                f"well {well!r} outside {self.rows}x{self.cols} plate"
            )
        return row, col

    def iter_wells(self) -> Iterator[str]:
        """Yield every well identifier in row-major order."""
        for r in range(self.rows):
            for c in range(self.cols):
                yield self.well_id(r, c)

    def edge_mask(self, depth: int = 1) -> np.ndarray:
        """Boolean mask that is ``True`` for wells within ``depth`` of the border."""
        if depth < 1:
            raise PlateError("edge depth must be >= 1")
        mask = np.zeros((self.rows, self.cols), dtype=bool)
        mask[:depth, :] = True
        mask[-depth:, :] = True
        mask[:, :depth] = True
        mask[:, -depth:] = True
        return mask


@dataclass
class WellAnnotation:
    """Plate-map metadata for a single well."""

    well: str
    compound_id: str = ""
    concentration_um: float = float("nan")
    control_type: str = "sample"

    def __post_init__(self) -> None:
        self.control_type = self.control_type.strip().lower() or "sample"
        if self.control_type not in CONTROL_TYPES:
            raise PlateError(
                f"unknown control type {self.control_type!r}; "
                f"expected one of {CONTROL_TYPES}"
            )


@dataclass
class Plate:
    """A single plate: raw signal matrix plus optional per-well annotation.

    ``values`` is a ``(rows, cols)`` float array with ``nan`` for missing reads.
    """

    plate_id: str
    plate_format: PlateFormat
    values: np.ndarray
    annotations: dict[str, WellAnnotation] = field(default_factory=dict)
    readout: str = "signal"

    def __post_init__(self) -> None:
        self.values = np.asarray(self.values, dtype=float)
        expected = (self.plate_format.rows, self.plate_format.cols)
        if self.values.shape != expected:
            raise PlateError(
                f"plate {self.plate_id}: values shape {self.values.shape} "
                f"does not match plate format {expected}"
            )

    # -- access ---------------------------------------------------------
    def value(self, well: str) -> float:
        r, c = self.plate_format.coordinates(well)
        return float(self.values[r, c])

    def annotation(self, well: str) -> WellAnnotation:
        key = self._canonical(well)
        return self.annotations.get(key, WellAnnotation(well=key))

    def _canonical(self, well: str) -> str:
        r, c = self.plate_format.coordinates(well)
        return self.plate_format.well_id(r, c)

    def wells_of_type(self, control_type: str) -> list[str]:
        """Return canonical well identifiers annotated with ``control_type``."""
        control_type = control_type.lower()
        return sorted(
            w for w, a in self.annotations.items() if a.control_type == control_type
        )

    def control_values(self, control_type: str) -> np.ndarray:
        """Return finite signal values for all wells of a given control type."""
        wells = self.wells_of_type(control_type)
        vals = np.array([self.value(w) for w in wells], dtype=float)
        return vals[np.isfinite(vals)]

    def sample_wells(self) -> list[str]:
        return self.wells_of_type("sample")

    def mask_of_type(self, control_type: str) -> np.ndarray:
        """Boolean ``(rows, cols)`` mask of wells with the given control type."""
        mask = np.zeros(self.values.shape, dtype=bool)
        for well in self.wells_of_type(control_type):
            r, c = self.plate_format.coordinates(well)
            mask[r, c] = True
        return mask

    def with_values(self, values: np.ndarray) -> "Plate":
        """Return a copy of this plate carrying a new value matrix."""
        return Plate(
            plate_id=self.plate_id,
            plate_format=self.plate_format,
            values=np.asarray(values, dtype=float),
            annotations=dict(self.annotations),
            readout=self.readout,
        )

    def to_records(self) -> list[dict[str, object]]:
        """Flatten the plate into one record per well (row-major order)."""
        records: list[dict[str, object]] = []
        for r in range(self.plate_format.rows):
            for c in range(self.plate_format.cols):
                well = self.plate_format.well_id(r, c)
                ann = self.annotation(well)
                records.append(
                    {
                        "plate_id": self.plate_id,
                        "well": well,
                        "row": r,
                        "col": c,
                        "value": float(self.values[r, c]),
                        "compound_id": ann.compound_id,
                        "concentration_um": ann.concentration_um,
                        "control_type": ann.control_type,
                    }
                )
        return records


# -- parsing ------------------------------------------------------------


def _open_rows(path: str | Path) -> list[dict[str, str]]:
    with Path(path).open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh)
        if reader.fieldnames is None:
            raise PlateError(f"{path}: file has no header row")
        normalised = [f.strip().lower() for f in reader.fieldnames]
        rows = []
        for raw in reader:
            rows.append(
                {
                    key: (raw[orig] or "").strip()
                    for key, orig in zip(normalised, reader.fieldnames)
                }
            )
    return rows


def _require(columns: Iterable[str], present: Sequence[str], path: str | Path) -> None:
    missing = [c for c in columns if c not in present]
    if missing:
        raise PlateError(f"{path}: missing required column(s) {missing}")


def read_plate_csv(
    path: str | Path,
    *,
    plate_format: PlateFormat | None = None,
    value_column: str = "value",
) -> list[Plate]:
    """Read a long-format plate reading CSV.

    Required columns: ``plate_id``, ``well`` and a value column (default
    ``value``).  Rows for several plates may be interleaved.  Wells absent from
    the file are filled with ``nan``.
    """
    rows = _open_rows(path)
    if not rows:
        raise PlateError(f"{path}: no data rows")
    _require(["plate_id", "well", value_column], list(rows[0]), path)

    grouped: dict[str, list[dict[str, str]]] = {}
    for row in rows:
        grouped.setdefault(row["plate_id"], []).append(row)

    plates: list[Plate] = []
    for plate_id, plate_rows in grouped.items():
        fmt = plate_format or _infer_format(r["well"] for r in plate_rows)
        values = np.full((fmt.rows, fmt.cols), np.nan)
        for row in plate_rows:
            r, c = fmt.coordinates(row["well"])
            text = row[value_column]
            values[r, c] = float(text) if text else np.nan
        plates.append(Plate(plate_id=plate_id, plate_format=fmt, values=values))
    return plates


def read_matrix_csv(
    path: str | Path,
    *,
    plate_id: str | None = None,
) -> Plate:
    """Read a grid-shaped plate CSV whose first column holds the row labels.

    The header row holds column numbers; each remaining row starts with the
    alphabetic row label followed by one value per column.
    """
    with Path(path).open("r", encoding="utf-8-sig", newline="") as fh:
        rows = [r for r in csv.reader(fh) if any(cell.strip() for cell in r)]
    if len(rows) < 2:
        raise PlateError(f"{path}: matrix file needs a header and at least one row")
    n_cols = len(rows[0]) - 1
    data = []
    for line in rows[1:]:
        if len(line) - 1 != n_cols:
            raise PlateError(f"{path}: ragged matrix row {line[0]!r}")
        data.append([float(cell) if cell.strip() else np.nan for cell in line[1:]])
    values = np.asarray(data, dtype=float)
    fmt = PlateFormat.from_shape(values.shape[0], values.shape[1])
    return Plate(
        plate_id=plate_id or Path(path).stem,
        plate_format=fmt,
        values=values,
    )


def infer_plate_format(wells: Iterable[str]) -> PlateFormat:
    """Return the smallest supported plate format containing every well given."""
    return _infer_format(wells)


def _infer_format(wells: Iterable[str]) -> PlateFormat:
    max_row = -1
    max_col = -1
    for well in wells:
        match = _WELL_RE.match(well)
        if match is None:
            raise PlateError(f"unparseable well identifier: {well!r}")
        max_row = max(max_row, row_index(match.group(1)))
        max_col = max(max_col, int(match.group(2)) - 1)
    for n_wells in sorted(PLATE_GEOMETRY):
        rows, cols = PLATE_GEOMETRY[n_wells]
        if max_row < rows and max_col < cols:
            return PlateFormat(n_wells)
    raise PlateError(
        f"wells extend to row {max_row} / column {max_col}, "
        "which exceeds the largest supported plate"
    )


def read_plate_map_csv(path: str | Path) -> dict[str, dict[str, WellAnnotation]]:
    """Read a plate-map CSV into ``{plate_id: {well: WellAnnotation}}``.

    Required columns: ``plate_id``, ``well``.  Optional columns:
    ``compound_id``, ``concentration_um``, ``control_type``.  A plate map whose
    ``plate_id`` is ``*`` or ``ALL`` is treated as a template applied to every
    plate that has no map of its own.
    """
    rows = _open_rows(path)
    if not rows:
        raise PlateError(f"{path}: no data rows")
    _require(["plate_id", "well"], list(rows[0]), path)

    out: dict[str, dict[str, WellAnnotation]] = {}
    for row in rows:
        conc_text = row.get("concentration_um", "")
        annotation = WellAnnotation(
            well=row["well"].strip().upper(),
            compound_id=row.get("compound_id", ""),
            concentration_um=float(conc_text) if conc_text else float("nan"),
            control_type=row.get("control_type", "sample") or "sample",
        )
        out.setdefault(row["plate_id"], {})[annotation.well] = annotation
    return out


def merge_plate_map(
    plates: Sequence[Plate],
    plate_map: dict[str, dict[str, WellAnnotation]],
) -> list[Plate]:
    """Attach plate-map annotations to plates, returning the same objects.

    Well identifiers are canonicalised to the plate's own zero-padded form so
    that ``B7`` in a map file matches ``B07`` on a 96-well plate.
    """
    template_key = next(
        (k for k in plate_map if k.strip() in {"*", "ALL", "all"}), None
    )
    for plate in plates:
        entries = plate_map.get(plate.plate_id)
        if entries is None and template_key is not None:
            entries = plate_map[template_key]
        if entries is None:
            continue
        canonical: dict[str, WellAnnotation] = {}
        for well, annotation in entries.items():
            r, c = plate.plate_format.coordinates(well)
            key = plate.plate_format.well_id(r, c)
            canonical[key] = WellAnnotation(
                well=key,
                compound_id=annotation.compound_id,
                concentration_um=annotation.concentration_um,
                control_type=annotation.control_type,
            )
        plate.annotations = canonical
    return list(plates)

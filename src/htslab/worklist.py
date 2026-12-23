"""Vendor-neutral liquid-handling worklist model and exporters.

This module defines an abstract transfer model - source plate/well,
destination plate/well, volume, tip handling and optional mix steps - and
writes it out as either a plain pick-list CSV or a generic JSON protocol
document whose schema is defined in this repository.

It deliberately does **not** implement, reproduce or claim compatibility with
any specific instrument vendor's proprietary scripting language or file
format.  Adapting the abstract worklist to a particular instrument is the job
of a separate exporter that a user writes against their own documentation.
"""

from __future__ import annotations

import csv
import json
from dataclasses import asdict, dataclass, field
from datetime import date
from pathlib import Path
from typing import Iterable, Sequence

from .plates import PlateFormat, infer_plate_format

WORKLIST_SCHEMA_VERSION = "htslab-worklist/1"

TIP_POLICIES = ("new_tip_each_transfer", "reuse_within_source", "fixed_tip_wash")
LIQUID_CLASSES = ("aqueous", "dmso", "serum", "viscous", "volatile")


class WorklistError(ValueError):
    """Raised for invalid worklist definitions."""


@dataclass
class MixStep:
    """Aspirate/dispense mixing performed in the destination well."""

    volume_ul: float
    repeats: int = 3

    def __post_init__(self) -> None:
        if self.volume_ul <= 0:
            raise WorklistError("mix volume must be positive")
        if self.repeats < 1:
            raise WorklistError("mix repeats must be >= 1")


@dataclass
class Labware:
    """A plate or reservoir participating in the worklist."""

    labware_id: str
    plate_format: int = 96
    role: str = "source"
    description: str = ""

    def __post_init__(self) -> None:
        PlateFormat(self.plate_format)
        if self.role not in {"source", "destination", "reservoir", "waste"}:
            raise WorklistError(f"unknown labware role: {self.role!r}")


@dataclass
class Transfer:
    """A single liquid transfer from one well to another."""

    source_labware: str
    source_well: str
    destination_labware: str
    destination_well: str
    volume_ul: float
    tip_policy: str = "new_tip_each_transfer"
    liquid_class: str = "aqueous"
    mix_after: MixStep | None = None
    comment: str = ""

    def __post_init__(self) -> None:
        if self.volume_ul <= 0:
            raise WorklistError(
                f"transfer volume must be positive, got {self.volume_ul}"
            )
        if self.tip_policy not in TIP_POLICIES:
            raise WorklistError(
                f"unknown tip policy {self.tip_policy!r}; expected one of {TIP_POLICIES}"
            )
        if self.liquid_class not in LIQUID_CLASSES:
            raise WorklistError(
                f"unknown liquid class {self.liquid_class!r}; "
                f"expected one of {LIQUID_CLASSES}"
            )

    def to_dict(self) -> dict[str, object]:
        data = asdict(self)
        if self.mix_after is None:
            data.pop("mix_after")
        return data


@dataclass
class Worklist:
    """An ordered set of transfers plus the labware they reference."""

    name: str
    labware: list[Labware] = field(default_factory=list)
    transfers: list[Transfer] = field(default_factory=list)
    operator_id: str = "unspecified"
    created: str = field(default_factory=lambda: date.today().isoformat())
    notes: str = ""

    def add_labware(self, item: Labware) -> None:
        if any(l.labware_id == item.labware_id for l in self.labware):
            raise WorklistError(f"duplicate labware id {item.labware_id!r}")
        self.labware.append(item)

    def add_transfer(self, transfer: Transfer) -> None:
        known = {l.labware_id for l in self.labware}
        for labware_id in (transfer.source_labware, transfer.destination_labware):
            if labware_id not in known:
                raise WorklistError(f"transfer references unknown labware {labware_id!r}")
        self.transfers.append(transfer)

    def validate(self) -> list[str]:
        """Return a list of problems; an empty list means the worklist is sound."""
        problems: list[str] = []
        formats = {l.labware_id: PlateFormat(l.plate_format) for l in self.labware}
        seen_destinations: set[tuple[str, str]] = set()
        for index, transfer in enumerate(self.transfers):
            for labware_id, well in (
                (transfer.source_labware, transfer.source_well),
                (transfer.destination_labware, transfer.destination_well),
            ):
                try:
                    formats[labware_id].coordinates(well)
                except Exception as exc:  # noqa: BLE001 - reported, not raised
                    problems.append(f"transfer {index}: {exc}")
            key = (transfer.destination_labware, transfer.destination_well.upper())
            if key in seen_destinations and transfer.mix_after is None:
                problems.append(
                    f"transfer {index}: repeated dispense into {key[0]}:{key[1]} "
                    "without a mix step"
                )
            seen_destinations.add(key)
        return problems

    def total_volume_ul(self) -> float:
        return float(sum(t.volume_ul for t in self.transfers))

    def volume_by_source(self) -> dict[str, float]:
        totals: dict[str, float] = {}
        for transfer in self.transfers:
            key = f"{transfer.source_labware}:{transfer.source_well}"
            totals[key] = totals.get(key, 0.0) + transfer.volume_ul
        return totals

    def tip_count(self) -> int:
        """Number of tips consumed under the declared tip policies."""
        tips = 0
        last_source: tuple[str, str] | None = None
        for transfer in self.transfers:
            source = (transfer.source_labware, transfer.source_well.upper())
            if transfer.tip_policy == "new_tip_each_transfer":
                tips += 1
                last_source = None
            elif transfer.tip_policy == "reuse_within_source":
                if source != last_source:
                    tips += 1
                last_source = source
            else:  # fixed_tip_wash - washed, never replaced
                last_source = None
        return tips

    def summary(self) -> dict[str, object]:
        return {
            "name": self.name,
            "n_transfers": len(self.transfers),
            "total_volume_ul": self.total_volume_ul(),
            "estimated_tips": self.tip_count(),
            "labware": [l.labware_id for l in self.labware],
            "problems": self.validate(),
        }

    # -- exporters ------------------------------------------------------
    def to_dict(self) -> dict[str, object]:
        return {
            "schema": WORKLIST_SCHEMA_VERSION,
            "name": self.name,
            "created": self.created,
            "operator_id": self.operator_id,
            "notes": self.notes,
            "labware": [asdict(l) for l in self.labware],
            "transfers": [t.to_dict() for t in self.transfers],
            "summary": self.summary(),
        }

    def write_json(self, path: str | Path) -> Path:
        """Write the generic JSON protocol document defined by this repository."""
        target = Path(path)
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(
            json.dumps(self.to_dict(), indent=2, sort_keys=False) + "\n",
            encoding="utf-8",
        )
        return target

    def write_picklist_csv(self, path: str | Path) -> Path:
        """Write a plain pick-list CSV, one row per transfer."""
        target = Path(path)
        target.parent.mkdir(parents=True, exist_ok=True)
        fieldnames = [
            "transfer_index",
            "source_labware",
            "source_well",
            "destination_labware",
            "destination_well",
            "volume_ul",
            "tip_policy",
            "liquid_class",
            "mix_volume_ul",
            "mix_repeats",
            "comment",
        ]
        with target.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=fieldnames)
            writer.writeheader()
            for index, transfer in enumerate(self.transfers):
                writer.writerow(
                    {
                        "transfer_index": index,
                        "source_labware": transfer.source_labware,
                        "source_well": transfer.source_well,
                        "destination_labware": transfer.destination_labware,
                        "destination_well": transfer.destination_well,
                        "volume_ul": f"{transfer.volume_ul:g}",
                        "tip_policy": transfer.tip_policy,
                        "liquid_class": transfer.liquid_class,
                        "mix_volume_ul": (
                            f"{transfer.mix_after.volume_ul:g}"
                            if transfer.mix_after
                            else ""
                        ),
                        "mix_repeats": (
                            transfer.mix_after.repeats if transfer.mix_after else ""
                        ),
                        "comment": transfer.comment,
                    }
                )
        return target


def read_picklist_csv(path: str | Path, name: str | None = None) -> Worklist:
    """Read back a pick-list CSV written by :meth:`Worklist.write_picklist_csv`.

    Labware densities are not stored in the CSV, so the smallest plate format
    that contains every referenced well is inferred for each labware item.
    """
    target = Path(path)
    worklist = Worklist(name=name or target.stem)
    with target.open("r", encoding="utf-8-sig", newline="") as fh:
        rows = list(csv.DictReader(fh))
    roles: dict[str, str] = {}
    wells: dict[str, list[str]] = {}
    for row in rows:
        for key, role in (
            ("source_labware", "source"),
            ("destination_labware", "destination"),
        ):
            labware_id = row[key]
            roles.setdefault(labware_id, role)
            wells.setdefault(labware_id, []).append(row[key.replace("labware", "well")])
    for labware_id, role in roles.items():
        worklist.add_labware(
            Labware(
                labware_id=labware_id,
                plate_format=infer_plate_format(wells[labware_id]).n_wells,
                role=role,
            )
        )
    for row in rows:
        mix = None
        if row.get("mix_volume_ul"):
            mix = MixStep(
                volume_ul=float(row["mix_volume_ul"]),
                repeats=int(row["mix_repeats"] or 3),
            )
        worklist.add_transfer(
            Transfer(
                source_labware=row["source_labware"],
                source_well=row["source_well"],
                destination_labware=row["destination_labware"],
                destination_well=row["destination_well"],
                volume_ul=float(row["volume_ul"]),
                tip_policy=row.get("tip_policy") or "new_tip_each_transfer",
                liquid_class=row.get("liquid_class") or "aqueous",
                mix_after=mix,
                comment=row.get("comment", ""),
            )
        )
    return worklist


# -- worklist builders --------------------------------------------------


def build_cherry_pick(
    name: str,
    picks: Iterable[tuple[str, str]],
    *,
    source_format: int = 384,
    destination_labware: str = "CHERRY-DEST-01",
    destination_format: int = 96,
    volume_ul: float = 2.0,
    tip_policy: str = "new_tip_each_transfer",
    liquid_class: str = "dmso",
) -> Worklist:
    """Build a cherry-pick worklist from ``(source_labware, source_well)`` pairs.

    Destination wells are filled in row-major order on a fresh destination
    plate; the function raises if the picks do not fit.
    """
    picks = list(picks)
    dest_format = PlateFormat(destination_format)
    if len(picks) > dest_format.n_wells:
        raise WorklistError(
            f"{len(picks)} picks do not fit on a {dest_format.n_wells}-well plate"
        )
    worklist = Worklist(name=name, notes="Cherry-pick of selected primary-screen hits.")
    for labware_id in sorted({p[0] for p in picks}):
        worklist.add_labware(
            Labware(labware_id=labware_id, plate_format=source_format, role="source")
        )
    worklist.add_labware(
        Labware(
            labware_id=destination_labware,
            plate_format=destination_format,
            role="destination",
        )
    )
    dest_wells = list(dest_format.iter_wells())
    for index, (source_labware, source_well) in enumerate(picks):
        worklist.add_transfer(
            Transfer(
                source_labware=source_labware,
                source_well=source_well,
                destination_labware=destination_labware,
                destination_well=dest_wells[index],
                volume_ul=volume_ul,
                tip_policy=tip_policy,
                liquid_class=liquid_class,
                comment="cherry-pick",
            )
        )
    return worklist


def build_serial_dilution(
    name: str,
    *,
    plate_labware: str = "DRC-PLATE-01",
    plate_format: int = 96,
    diluent_labware: str = "DILUENT-RESERVOIR",
    start_wells: Sequence[str] = ("A01",),
    n_steps: int = 8,
    transfer_volume_ul: float = 20.0,
    diluent_volume_ul: float = 180.0,
    mix_volume_ul: float = 50.0,
) -> Worklist:
    """Build a column-wise serial dilution worklist.

    Each start well is diluted downwards through ``n_steps`` rows: diluent is
    added to every step well first, then compound is carried from each well to
    the next with a mix step, which is the ordinary way a dilution series is
    laid out by hand or by robot.
    """
    fmt = PlateFormat(plate_format)
    if n_steps < 2:
        raise WorklistError("a dilution series needs at least two steps")
    worklist = Worklist(
        name=name, notes="Column-wise serial dilution for dose-response follow-up."
    )
    worklist.add_labware(
        Labware(
            labware_id=diluent_labware,
            plate_format=96,
            role="reservoir",
            description="Assay buffer or medium used as diluent.",
        )
    )
    worklist.add_labware(
        Labware(labware_id=plate_labware, plate_format=plate_format, role="destination")
    )

    for start in start_wells:
        row, col = fmt.coordinates(start)
        if row + n_steps > fmt.rows:
            raise WorklistError(
                f"dilution from {start} with {n_steps} steps runs off the plate"
            )
        series = [fmt.well_id(row + step, col) for step in range(n_steps)]
        for well in series[1:]:
            worklist.add_transfer(
                Transfer(
                    source_labware=diluent_labware,
                    source_well="A01",
                    destination_labware=plate_labware,
                    destination_well=well,
                    volume_ul=diluent_volume_ul,
                    tip_policy="reuse_within_source",
                    liquid_class="aqueous",
                    comment="diluent addition",
                )
            )
        for source_well, dest_well in zip(series, series[1:]):
            worklist.add_transfer(
                Transfer(
                    source_labware=plate_labware,
                    source_well=source_well,
                    destination_labware=plate_labware,
                    destination_well=dest_well,
                    volume_ul=transfer_volume_ul,
                    tip_policy="new_tip_each_transfer",
                    liquid_class="dmso",
                    mix_after=MixStep(volume_ul=mix_volume_ul, repeats=3),
                    comment="serial transfer",
                )
            )
    return worklist

"""End-to-end screening analysis pipeline.

Ties together loading, quality control, positional-artefact correction,
normalisation, hit calling, replicate concordance, concentration-response
fitting and cherry-pick worklist generation.
"""

from __future__ import annotations

import csv
import json
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Sequence

import numpy as np

from .doseresponse import CurveFit, FitError, fit_dose_response, quality_flag
from .hits import (
    HitCall,
    HitCriteria,
    ReplicateConcordance,
    call_hits,
    confirmed_hits,
    replicate_concordance,
)
from .normalize import (
    EdgeEffectResult,
    MedianPolishResult,
    correct_positional_effects,
    detect_edge_effect,
    percent_inhibition,
)
from .plates import Plate, merge_plate_map, read_plate_csv, read_plate_map_csv
from .qc import PlateQC, QCThresholds, assess_plate
from .worklist import Worklist, build_cherry_pick

_REPLICATE_RE = re.compile(r"^(?P<base>.+)-R(?P<rep>\d+)$", re.IGNORECASE)


@dataclass
class PlateResult:
    """Everything computed for a single plate."""

    plate_id: str
    qc: PlateQC
    edge_before: EdgeEffectResult
    edge_after: EdgeEffectResult
    polish: MedianPolishResult
    normalised: Plate
    hits: list[HitCall]

    @property
    def n_hits(self) -> int:
        return sum(1 for h in self.hits if h.is_hit)

    def to_dict(self) -> dict[str, object]:
        return {
            "plate_id": self.plate_id,
            "qc": self.qc.to_dict(),
            "edge_effect_before_correction": self.edge_before.to_dict(),
            "edge_effect_after_correction": self.edge_after.to_dict(),
            "row_effect_max_abs": self.polish.max_abs_row_effect,
            "col_effect_max_abs": self.polish.max_abs_col_effect,
            "n_hits": self.n_hits,
            "hits": [h.to_dict() for h in self.hits if h.is_hit],
        }


@dataclass
class ScreenResult:
    """Aggregated result of a screening run."""

    plates: list[PlateResult] = field(default_factory=list)
    concordance: dict[str, ReplicateConcordance] = field(default_factory=dict)
    confirmed: dict[str, list[str]] = field(default_factory=dict)
    curves: dict[str, CurveFit] = field(default_factory=dict)

    def to_dict(self) -> dict[str, object]:
        return {
            "plates": [p.to_dict() for p in self.plates],
            "replicate_concordance": {
                k: v.to_dict() for k, v in self.concordance.items()
            },
            "confirmed_hits": self.confirmed,
            "dose_response": {
                k: {**v.to_dict(), "quality": quality_flag(v)}
                for k, v in self.curves.items()
            },
        }


def load_screen(
    readings_csv: str | Path,
    plate_map_csv: str | Path | None = None,
    *,
    value_column: str = "value",
) -> list[Plate]:
    """Load plate readings and attach plate-map annotations if supplied."""
    plates = read_plate_csv(readings_csv, value_column=value_column)
    if plate_map_csv is not None:
        merge_plate_map(plates, read_plate_map_csv(plate_map_csv))
    return plates


def analyse_plate(
    plate: Plate,
    *,
    thresholds: QCThresholds | None = None,
    criteria: HitCriteria | None = None,
    correct_positional: bool = True,
) -> PlateResult:
    """Run QC, artefact correction, normalisation and hit calling on one plate.

    Order of operations: quality control and the raw edge test run on the
    unmodified plate; normalisation then uses the raw control wells; positional
    correction is applied afterwards to the sample field only, so controls keep
    their defining role.
    """
    qc = assess_plate(plate, thresholds)
    edge_before = detect_edge_effect(plate)
    normalised = percent_inhibition(plate).plate
    corrected, polish = correct_positional_effects(normalised)
    if correct_positional:
        normalised = corrected
    edge_after = detect_edge_effect(corrected)
    hits = call_hits(normalised, criteria)
    return PlateResult(
        plate_id=plate.plate_id,
        qc=qc,
        edge_before=edge_before,
        edge_after=edge_after,
        polish=polish,
        normalised=normalised,
        hits=hits,
    )


def _replicate_groups(results: Sequence[PlateResult]) -> dict[str, list[PlateResult]]:
    groups: dict[str, list[PlateResult]] = {}
    for result in results:
        match = _REPLICATE_RE.match(result.plate_id)
        base = match.group("base") if match else result.plate_id
        groups.setdefault(base, []).append(result)
    return groups


def load_dose_response(path: str | Path) -> dict[str, dict[str, np.ndarray]]:
    """Read a long-format concentration-response CSV grouped by compound.

    Required columns: ``compound_id``, ``concentration_um``,
    ``percent_inhibition``.  An optional ``true_ic50_um`` column (present in
    the bundled synthetic data) is carried through for comparison.
    """
    grouped: dict[str, dict[str, list[float]]] = {}
    with Path(path).open("r", encoding="utf-8-sig", newline="") as fh:
        for row in csv.DictReader(fh):
            entry = grouped.setdefault(
                row["compound_id"], {"concentration_um": [], "percent_inhibition": [], "true_ic50_um": []}
            )
            entry["concentration_um"].append(float(row["concentration_um"]))
            entry["percent_inhibition"].append(float(row["percent_inhibition"]))
            if row.get("true_ic50_um"):
                entry["true_ic50_um"].append(float(row["true_ic50_um"]))
    return {
        compound: {k: np.asarray(v, dtype=float) for k, v in entry.items()}
        for compound, entry in grouped.items()
    }


def run_screen(
    readings_csv: str | Path,
    plate_map_csv: str | Path | None = None,
    *,
    dose_response_csv: str | Path | None = None,
    thresholds: QCThresholds | None = None,
    criteria: HitCriteria | None = None,
    correct_positional: bool = True,
) -> ScreenResult:
    """Run the full analysis over every plate in a readings file."""
    plates = load_screen(readings_csv, plate_map_csv)
    results = [
        analyse_plate(
            p,
            thresholds=thresholds,
            criteria=criteria,
            correct_positional=correct_positional,
        )
        for p in plates
    ]
    screen = ScreenResult(plates=results)

    for base, group in _replicate_groups(results).items():
        if len(group) >= 2:
            screen.concordance[base] = replicate_concordance(
                group[0].hits, group[1].hits
            )
            screen.confirmed[base] = confirmed_hits(group[0].hits, group[1].hits)

    if dose_response_csv is not None:
        for compound, data in load_dose_response(dose_response_csv).items():
            try:
                screen.curves[compound] = fit_dose_response(
                    data["concentration_um"], data["percent_inhibition"]
                )
            except FitError:
                continue
    return screen


def cherry_pick_from_screen(
    screen: ScreenResult,
    *,
    name: str = "confirmed-hit-cherry-pick",
    max_picks: int = 96,
    source_format: int = 384,
) -> Worklist:
    """Build a cherry-pick worklist for confirmed hits across the screen."""
    picks: list[tuple[str, str]] = []
    seen: set[str] = set()
    for result in screen.plates:
        confirmed = set()
        for base, compounds in screen.confirmed.items():
            if result.plate_id.startswith(base):
                confirmed |= set(compounds)
        for hit in result.hits:
            if not hit.is_hit or not hit.compound_id or hit.compound_id in seen:
                continue
            if confirmed and hit.compound_id not in confirmed:
                continue
            picks.append((result.plate_id, hit.well))
            seen.add(hit.compound_id)
            if len(picks) >= max_picks:
                break
        if len(picks) >= max_picks:
            break
    return build_cherry_pick(name, picks, source_format=source_format)


def write_report_json(screen: ScreenResult, path: str | Path) -> Path:
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(json.dumps(screen.to_dict(), indent=2) + "\n", encoding="utf-8")
    return target

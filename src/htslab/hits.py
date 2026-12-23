"""Hit calling from normalised plate data.

Methods implemented:

* Robust z-score using the plate median and the median absolute deviation
  scaled by 1.4826 so that it estimates the standard deviation of a normal
  distribution (Rousseeuw & Croux, 1993, *Journal of the American Statistical
  Association*).  The use of median/MAD statistics for screening hit selection
  is described by Malo et al. (2006), *Nature Biotechnology*.
* Replicate concordance: agreement of hit calls across replicate plates plus
  the Pearson and Spearman correlation of replicate activities.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable, Sequence

import numpy as np
from scipy import stats

from .plates import Plate

MAD_SCALE = 1.4826


def mad(values: Sequence[float] | np.ndarray, *, scale: float = MAD_SCALE) -> float:
    """Median absolute deviation, scaled to be consistent with the normal sd."""
    arr = np.asarray(values, dtype=float).ravel()
    arr = arr[np.isfinite(arr)]
    if arr.size == 0:
        return float("nan")
    return float(scale * np.median(np.abs(arr - np.median(arr))))


def robust_zscores(
    values: Sequence[float] | np.ndarray,
    *,
    reference: Sequence[float] | np.ndarray | None = None,
) -> np.ndarray:
    """Robust z-scores ``(x - median) / (1.4826 * MAD)``.

    ``reference`` selects the population whose median and MAD define the null
    distribution; by default the values themselves are used.
    """
    arr = np.asarray(values, dtype=float)
    ref = arr if reference is None else np.asarray(reference, dtype=float)
    ref = ref[np.isfinite(ref)]
    if ref.size == 0:
        return np.full(arr.shape, np.nan)
    centre = float(np.median(ref))
    spread = mad(ref)
    if spread == 0.0 or not np.isfinite(spread):
        return np.full(arr.shape, np.nan)
    return (arr - centre) / spread


@dataclass
class HitCall:
    """Hit-selection outcome for one well."""

    plate_id: str
    well: str
    compound_id: str
    activity: float
    robust_z: float
    direction: str
    is_hit: bool

    def to_dict(self) -> dict[str, object]:
        return {
            "plate_id": self.plate_id,
            "well": self.well,
            "compound_id": self.compound_id,
            "activity": self.activity,
            "robust_z": self.robust_z,
            "direction": self.direction,
            "is_hit": self.is_hit,
        }


@dataclass
class HitCriteria:
    """Thresholds applied during hit selection."""

    z_threshold: float = 3.0
    direction: str = "both"
    min_activity: float | None = None

    def __post_init__(self) -> None:
        if self.direction not in {"up", "down", "both"}:
            raise ValueError("direction must be 'up', 'down' or 'both'")
        if self.z_threshold <= 0:
            raise ValueError("z_threshold must be positive")


def call_hits(plate: Plate, criteria: HitCriteria | None = None) -> list[HitCall]:
    """Call hits on the sample wells of a normalised plate.

    The null distribution is estimated from the sample wells themselves, which
    assumes that active compounds are a small minority of the plate - the usual
    situation in a primary screen.
    """
    criteria = criteria or HitCriteria()
    wells = plate.sample_wells() or list(plate.plate_format.iter_wells())
    activities = np.array([plate.value(w) for w in wells], dtype=float)
    zs = robust_zscores(activities, reference=activities)

    calls: list[HitCall] = []
    for well, activity, z in zip(wells, activities, zs):
        direction = "none"
        is_hit = False
        if np.isfinite(z):
            if z >= criteria.z_threshold and criteria.direction in {"up", "both"}:
                direction, is_hit = "up", True
            elif z <= -criteria.z_threshold and criteria.direction in {"down", "both"}:
                direction, is_hit = "down", True
        if is_hit and criteria.min_activity is not None:
            if not (abs(activity) >= criteria.min_activity):
                is_hit = False
                direction = "none"
        calls.append(
            HitCall(
                plate_id=plate.plate_id,
                well=well,
                compound_id=plate.annotation(well).compound_id,
                activity=float(activity),
                robust_z=float(z),
                direction=direction,
                is_hit=is_hit,
            )
        )
    return calls


@dataclass
class ReplicateConcordance:
    """Agreement between two replicate runs of the same compound set."""

    n_compounds: int
    n_hits_a: int
    n_hits_b: int
    n_hits_both: int
    jaccard: float
    pearson_r: float
    spearman_rho: float

    def to_dict(self) -> dict[str, object]:
        return {
            "n_compounds": self.n_compounds,
            "n_hits_a": self.n_hits_a,
            "n_hits_b": self.n_hits_b,
            "n_hits_both": self.n_hits_both,
            "jaccard": self.jaccard,
            "pearson_r": self.pearson_r,
            "spearman_rho": self.spearman_rho,
        }


def replicate_concordance(
    calls_a: Iterable[HitCall],
    calls_b: Iterable[HitCall],
) -> ReplicateConcordance:
    """Compare two replicate hit lists keyed on compound identifier.

    Wells without a compound identifier are ignored, as they cannot be matched
    across plates.
    """
    map_a = {c.compound_id: c for c in calls_a if c.compound_id}
    map_b = {c.compound_id: c for c in calls_b if c.compound_id}
    shared = sorted(set(map_a) & set(map_b))
    if not shared:
        return ReplicateConcordance(0, 0, 0, 0, float("nan"), float("nan"), float("nan"))

    act_a = np.array([map_a[k].activity for k in shared], dtype=float)
    act_b = np.array([map_b[k].activity for k in shared], dtype=float)
    hits_a = {k for k in shared if map_a[k].is_hit}
    hits_b = {k for k in shared if map_b[k].is_hit}
    union = hits_a | hits_b
    intersection = hits_a & hits_b

    ok = np.isfinite(act_a) & np.isfinite(act_b)
    if ok.sum() >= 3 and np.std(act_a[ok]) > 0 and np.std(act_b[ok]) > 0:
        pearson = float(stats.pearsonr(act_a[ok], act_b[ok]).statistic)
        spearman = float(stats.spearmanr(act_a[ok], act_b[ok]).statistic)
    else:
        pearson = spearman = float("nan")

    return ReplicateConcordance(
        n_compounds=len(shared),
        n_hits_a=len(hits_a),
        n_hits_b=len(hits_b),
        n_hits_both=len(intersection),
        jaccard=float(len(intersection) / len(union)) if union else float("nan"),
        pearson_r=pearson,
        spearman_rho=spearman,
    )


def confirmed_hits(calls_a: Iterable[HitCall], calls_b: Iterable[HitCall]) -> list[str]:
    """Compound identifiers called as hits in the same direction in both runs."""
    map_b = {c.compound_id: c for c in calls_b if c.compound_id}
    out = []
    for call in calls_a:
        other = map_b.get(call.compound_id)
        if (
            call.is_hit
            and call.compound_id
            and other is not None
            and other.is_hit
            and other.direction == call.direction
        ):
            out.append(call.compound_id)
    return sorted(set(out))

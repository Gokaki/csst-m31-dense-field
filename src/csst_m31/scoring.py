"""Scoring helpers for CSST M31 catalog optimization."""

from __future__ import annotations

from dataclasses import asdict, dataclass
import math


@dataclass(frozen=True)
class ScoringWeights:
    recall: float = 20.0
    purity: float = 20.0
    photometry: float = 30.0
    astrometry: float = 30.0

    @property
    def total(self) -> float:
        return self.recall + self.purity + self.photometry + self.astrometry


@dataclass(frozen=True)
class ScoringTargets:
    recall: float = 0.95
    purity: float = 0.98
    photometric_rms_mag: float = 0.05
    astrometric_rms_mas: float = 1.0


@dataclass(frozen=True)
class ScoreBreakdown:
    recall_points: float
    purity_points: float
    photometry_points: float
    astrometry_points: float
    total_score: float
    known_score_weight: float
    normalized_known_score: float

    def as_dict(self) -> dict[str, float]:
        return asdict(self)


DEFAULT_WEIGHTS = ScoringWeights()
DEFAULT_TARGETS = ScoringTargets()


def finite_float(value: float | int | str | None) -> float | None:
    if value is None:
        return None
    try:
        result = float(value)
    except (TypeError, ValueError):
        return None
    return result if math.isfinite(result) else None


def higher_is_better_points(value: float | None, target: float, weight: float) -> tuple[float, float]:
    metric = finite_float(value)
    if metric is None or target <= 0:
        return 0.0, 0.0
    fraction = max(0.0, min(metric / target, 1.0))
    return weight * fraction, weight


def lower_is_better_points(value: float | None, target: float, weight: float) -> tuple[float, float]:
    metric = finite_float(value)
    if metric is None or target <= 0:
        return 0.0, 0.0
    if metric <= 0:
        return weight, weight
    fraction = max(0.0, min(target / metric, 1.0))
    return weight * fraction, weight


def score_metrics(
    *,
    recall: float | None = None,
    purity: float | None = None,
    photometric_rms_mag: float | None = None,
    astrometric_rms_mas: float | None = None,
    targets: ScoringTargets = DEFAULT_TARGETS,
    weights: ScoringWeights = DEFAULT_WEIGHTS,
) -> ScoreBreakdown:
    """Return a 100-point surrogate score from the four challenge metrics.

    Missing inputs receive zero conservative points, while
    ``normalized_known_score`` reports the score renormalized over only the
    metrics that were actually supplied.
    """

    recall_points, recall_weight = higher_is_better_points(recall, targets.recall, weights.recall)
    purity_points, purity_weight = higher_is_better_points(purity, targets.purity, weights.purity)
    phot_points, phot_weight = lower_is_better_points(
        photometric_rms_mag,
        targets.photometric_rms_mag,
        weights.photometry,
    )
    ast_points, ast_weight = lower_is_better_points(
        astrometric_rms_mas,
        targets.astrometric_rms_mas,
        weights.astrometry,
    )

    total = recall_points + purity_points + phot_points + ast_points
    known_weight = recall_weight + purity_weight + phot_weight + ast_weight
    normalized = (total / known_weight * weights.total) if known_weight > 0 else math.nan
    return ScoreBreakdown(
        recall_points=recall_points,
        purity_points=purity_points,
        photometry_points=phot_points,
        astrometry_points=ast_points,
        total_score=total,
        known_score_weight=known_weight,
        normalized_known_score=normalized,
    )


def purity_from_negative_proxy(negative_to_positive_proxy: float | None) -> float | None:
    """Convert a negative-image false-peak proxy into a rough purity estimate."""

    rate = finite_float(negative_to_positive_proxy)
    if rate is None:
        return None
    return max(0.0, min(1.0 - rate, 1.0))

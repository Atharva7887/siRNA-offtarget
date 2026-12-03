"""Calibration: a probability in a regulatory document must mean what it says (§6.3).

Discrimination and calibration are different things, and a model can be excellent at one
while useless at the other. AUROC is invariant to any monotone transform of the score,
so a model that ranks perfectly can still claim "80% chance this transcript falls" for
transcripts that fall 20% of the time. Under ICH S13 that number is read literally.

Guard rail
----------
Most scorers in this repo do **not** emit probabilities. siSPOTR POTS is an unbounded
weighted count; the siDirect rule returns degrees Celsius. Running calibration on those
and reporting an ECE would be meaningless -- the number would describe a unit mismatch,
not a model defect. So `reliability_diagram` refuses a score vector that is not in
[0, 1] unless explicitly told it has been transformed.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any


class CalibrationError(ValueError):
    pass


def looks_like_probability(scores: Sequence[float]) -> bool:
    return all(0.0 <= score <= 1.0 for score in scores)


@dataclass(frozen=True)
class Bin:
    low: float
    high: float
    count: int
    mean_predicted: float | None
    observed_rate: float | None

    @property
    def gap(self) -> float | None:
        if self.mean_predicted is None or self.observed_rate is None:
            return None
        return self.observed_rate - self.mean_predicted

    def to_dict(self) -> dict[str, Any]:
        return {
            "low": self.low,
            "high": self.high,
            "count": self.count,
            "mean_predicted": self.mean_predicted,
            "observed_rate": self.observed_rate,
            "gap": self.gap,
        }


@dataclass(frozen=True)
class Calibration:
    bins: tuple[Bin, ...]
    expected_calibration_error: float
    maximum_calibration_error: float
    brier_score: float
    n: int

    def to_dict(self) -> dict[str, Any]:
        return {
            "bins": [b.to_dict() for b in self.bins],
            "expected_calibration_error": self.expected_calibration_error,
            "maximum_calibration_error": self.maximum_calibration_error,
            "brier_score": self.brier_score,
            "n": self.n,
        }

    def render(self) -> str:
        """A text reliability diagram. Readable in a terminal and in a report."""
        lines = [
            "  bin          n   predicted   observed   gap",
            "  ---------- ---   ---------   --------   -----",
        ]
        for b in self.bins:
            if b.count == 0:
                lines.append(f"  [{b.low:.1f},{b.high:.1f})   0           -          -       -")
                continue
            lines.append(
                f"  [{b.low:.1f},{b.high:.1f}) {b.count:>5}      "
                f"{b.mean_predicted:.3f}      {b.observed_rate:.3f}  {b.gap:+.3f}"
            )
        lines.append(
            f"  ECE {self.expected_calibration_error:.4f}   "
            f"MCE {self.maximum_calibration_error:.4f}   "
            f"Brier {self.brier_score:.4f}"
        )
        return "\n".join(lines)


def brier_score(scores: Sequence[float], labels: Sequence[int]) -> float:
    return sum((s - y) ** 2 for s, y in zip(scores, labels)) / len(scores)


def reliability_diagram(
    scores: Sequence[float],
    labels: Sequence[int],
    *,
    n_bins: int = 10,
    assume_probability: bool = False,
) -> Calibration:
    """Bin predictions and compare predicted probability against observed frequency."""
    if len(scores) != len(labels):
        raise CalibrationError(
            f"{len(scores)} scores but {len(labels)} labels"
        )
    if not scores:
        raise CalibrationError("cannot calibrate an empty set")
    if n_bins < 2:
        raise CalibrationError(f"n_bins must be at least 2, got {n_bins}")
    if not assume_probability and not looks_like_probability(scores):
        low, high = min(scores), max(scores)
        raise CalibrationError(
            f"scores span [{low:.4g}, {high:.4g}], which is not a probability range. "
            "Calibration compares a predicted probability against an observed "
            "frequency; running it on a raw rule score (POTS counts, degrees Celsius) "
            "would produce a meaningless ECE. Map the score to a probability first, "
            "then pass assume_probability=True."
        )

    edges = [i / n_bins for i in range(n_bins + 1)]
    buckets: list[list[int]] = [[] for _ in range(n_bins)]
    for index, score in enumerate(scores):
        # Clamp so a score of exactly 1.0 lands in the final bin, not past the end.
        position = min(n_bins - 1, int(score * n_bins))
        buckets[position].append(index)

    bins = []
    ece = 0.0
    mce = 0.0
    for position, indices in enumerate(buckets):
        if not indices:
            bins.append(Bin(edges[position], edges[position + 1], 0, None, None))
            continue
        mean_predicted = sum(scores[i] for i in indices) / len(indices)
        observed = sum(labels[i] for i in indices) / len(indices)
        bins.append(
            Bin(
                low=edges[position],
                high=edges[position + 1],
                count=len(indices),
                mean_predicted=mean_predicted,
                observed_rate=observed,
            )
        )
        gap = abs(observed - mean_predicted)
        ece += (len(indices) / len(scores)) * gap
        mce = max(mce, gap)

    return Calibration(
        bins=tuple(bins),
        expected_calibration_error=ece,
        maximum_calibration_error=mce,
        brier_score=brier_score(scores, labels),
        n=len(scores),
    )

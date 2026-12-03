"""Comparable metric objects for baselines and, later, learned models.

Every scorer in this repo -- the three Phase-2 baselines and anything that follows --
emits one `MetricResult`. Same fields, same definitions, same JSON shape, so a model
can never be compared against a baseline on quietly different terms.

Ties are handled explicitly throughout
-------------------------------------
This is not a detail. Two of the three Phase-2 baselines produce heavily tied scores:
the siDirect seed-Tm rule gives one value per *compound* (so every transcript of a
compound ties), and the batch-only control gives one value per *batch*. Rank-based
code that breaks ties by input order will report an AUROC well above 0.5 for a scorer
that carries no information at all -- and the batch-only control exists precisely to
measure that floor. If it is flattered, the control is worthless.

So: ranks are averaged within tied groups, and every threshold sweep selects whole tied
groups at once. A scorer that assigns one constant to everything gets AUROC exactly
0.5 and retention exactly 1.0, which is the truth.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field
from typing import Any

#: Recall levels at which candidate reduction is reported.
#: §8: the commercial number is reduction at fixed recall, not AUC.
DEFAULT_RECALL_TARGETS: tuple[float, ...] = (0.90, 0.95, 0.99)


class MetricError(ValueError):
    pass


def _check(scores: Sequence[float], labels: Sequence[int]) -> None:
    if len(scores) != len(labels):
        raise MetricError(f"{len(scores)} scores but {len(labels)} labels")
    if not scores:
        raise MetricError("cannot evaluate an empty set")
    bad = {label for label in labels if label not in (0, 1)}
    if bad:
        raise MetricError(f"labels must be 0 or 1; found {sorted(bad)}")


def _average_ranks(scores: Sequence[float]) -> list[float]:
    """Ranks ascending, averaged within tied groups (1-based)."""
    order = sorted(range(len(scores)), key=lambda i: scores[i])
    ranks = [0.0] * len(scores)
    start = 0
    while start < len(order):
        stop = start
        while stop + 1 < len(order) and scores[order[stop + 1]] == scores[order[start]]:
            stop += 1
        shared = (start + stop) / 2.0 + 1.0  # 1-based average over the tied block
        for position in range(start, stop + 1):
            ranks[order[position]] = shared
        start = stop + 1
    return ranks


def auroc(scores: Sequence[float], labels: Sequence[int]) -> float | None:
    """Area under the ROC curve, tie-corrected (Mann-Whitney U).

    Returns None when one class is absent -- undefined, not 0.5, and reporting a
    number there would be a fabrication.
    """
    _check(scores, labels)
    n_pos = sum(labels)
    n_neg = len(labels) - n_pos
    if n_pos == 0 or n_neg == 0:
        return None
    ranks = _average_ranks(scores)
    rank_sum = sum(rank for rank, label in zip(ranks, labels) if label == 1)
    return (rank_sum - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg)


@dataclass(frozen=True, slots=True)
class _SweepPoint:
    threshold: float
    selected: int
    true_positives: int
    recall: float
    precision: float


def _sweep(scores: Sequence[float], labels: Sequence[int]) -> list[_SweepPoint]:
    """Threshold sweep, descending, selecting whole tied groups at a time."""
    n_pos = sum(labels)
    order = sorted(range(len(scores)), key=lambda i: -scores[i])
    points: list[_SweepPoint] = []
    selected = 0
    true_positives = 0
    index = 0
    while index < len(order):
        threshold = scores[order[index]]
        # Take every instance sharing this score; a threshold cannot split a tie.
        while index < len(order) and scores[order[index]] == threshold:
            selected += 1
            true_positives += labels[order[index]]
            index += 1
        points.append(
            _SweepPoint(
                threshold=threshold,
                selected=selected,
                true_positives=true_positives,
                recall=(true_positives / n_pos) if n_pos else 0.0,
                precision=true_positives / selected,
            )
        )
    return points


def average_precision(scores: Sequence[float], labels: Sequence[int]) -> float | None:
    """Area under the precision-recall curve, as a step-wise sum over tied groups."""
    _check(scores, labels)
    n_pos = sum(labels)
    if n_pos == 0 or n_pos == len(labels):
        return None
    total = 0.0
    previous_recall = 0.0
    for point in _sweep(scores, labels):
        total += point.precision * (point.recall - previous_recall)
        previous_recall = point.recall
    return total


def retention_at_recall(
    scores: Sequence[float], labels: Sequence[int], target: float
) -> tuple[float, float] | None:
    """(fraction of candidates retained, threshold) at the first point reaching `target`.

    **This is the commercial number.** Level 1 over-produces by design; the value of a
    Level-2 model is how much of that list it can discard while still keeping `target`
    of the true off-targets. Retention 0.2 at recall 0.95 means a reviewer reads a fifth
    of the candidates and still sees 95% of the real ones.

    Returns None when the target recall is unreachable, which only happens with no
    positives.
    """
    _check(scores, labels)
    if not 0.0 < target <= 1.0:
        raise MetricError(f"recall target must be in (0, 1], got {target}")
    if sum(labels) == 0:
        return None
    for point in _sweep(scores, labels):
        if point.recall >= target:
            return point.selected / len(scores), point.threshold
    return None  # pragma: no cover - the final point always has recall 1.0


@dataclass(frozen=True)
class MetricResult:
    """One scorer's performance on one evaluation set.

    `split` and `split_unit` are not decoration. Principle 1 says rows are not samples;
    recording *what* was held out alongside the number is what stops a row-level split
    being quietly compared against a compound-level one.
    """

    scorer: str
    split: str
    split_unit: str
    n: int
    n_positive: int
    n_groups: int
    auroc: float | None
    average_precision: float | None
    retention_at_recall: dict[str, float | None]
    threshold_at_recall: dict[str, float | None]
    distinct_scores: int
    notes: tuple[str, ...] = field(default_factory=tuple)

    @property
    def positive_rate(self) -> float:
        return self.n_positive / self.n

    def to_dict(self) -> dict[str, Any]:
        """Plain data, ready for `canonical_json`."""
        return {
            "scorer": self.scorer,
            "split": self.split,
            "split_unit": self.split_unit,
            "n": self.n,
            "n_positive": self.n_positive,
            "positive_rate": self.positive_rate,
            "n_groups": self.n_groups,
            "auroc": self.auroc,
            "average_precision": self.average_precision,
            "retention_at_recall": dict(self.retention_at_recall),
            "threshold_at_recall": dict(self.threshold_at_recall),
            "distinct_scores": self.distinct_scores,
            "notes": list(self.notes),
        }


def evaluate(
    scores: Sequence[float],
    labels: Sequence[int],
    *,
    scorer: str,
    split: str,
    split_unit: str,
    groups: Sequence[str] | None = None,
    recall_targets: Sequence[float] = DEFAULT_RECALL_TARGETS,
    notes: Sequence[str] = (),
) -> MetricResult:
    """Score a held-out set and emit the comparable metric object."""
    _check(scores, labels)
    distinct = len(set(scores))
    collected = list(notes)
    if distinct == 1:
        # Said out loud rather than left to be inferred from AUROC 0.5.
        collected.append(
            "scorer emitted a single constant value; it cannot rank within this set"
        )

    retention: dict[str, float | None] = {}
    thresholds: dict[str, float | None] = {}
    for target in recall_targets:
        key = f"{target:.2f}"
        result = retention_at_recall(scores, labels, target)
        retention[key] = None if result is None else result[0]
        thresholds[key] = None if result is None else result[1]

    return MetricResult(
        scorer=scorer,
        split=split,
        split_unit=split_unit,
        n=len(scores),
        n_positive=sum(labels),
        n_groups=len(set(groups)) if groups is not None else 0,
        auroc=auroc(scores, labels),
        average_precision=average_precision(scores, labels),
        retention_at_recall=retention,
        threshold_at_recall=thresholds,
        distinct_scores=distinct,
        notes=tuple(collected),
    )

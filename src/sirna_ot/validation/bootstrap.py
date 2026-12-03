"""Confidence intervals, resampled at the level the data is nested at (§6.3).

Every headline metric carries a CI. The harness refuses to emit one without.

Resampling rows would be wrong
------------------------------
A compound contributes thousands of rows, and those rows are not independent -- they
share a guide, a seed, a chemistry and an experiment. Resampling rows treats each as a
fresh observation and produces an interval far too narrow, which is worse than no
interval at all because it looks rigorous.

So the **cluster bootstrap** is used: whole groups (projects, or compounds) are
resampled with replacement, and every row of a drawn group comes with it. The interval
then reflects the number of *compounds* we actually have, which is the quantity that is
genuinely small.
"""

from __future__ import annotations

import math
import random
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from typing import Any

MetricFn = Callable[[Sequence[float], Sequence[int]], float | None]


class BootstrapError(ValueError):
    pass


@dataclass(frozen=True)
class Interval:
    """A point estimate with a bootstrap confidence interval."""

    point: float | None
    low: float | None
    high: float | None
    level: float
    n_resamples: int
    n_groups: int
    n_effective: int
    method: str = "cluster percentile bootstrap"

    @property
    def is_defined(self) -> bool:
        return self.point is not None and self.low is not None and self.high is not None

    @property
    def excludes(self) -> Callable[[float], bool]:
        def _excludes(value: float) -> bool:
            if not self.is_defined:
                return False
            return value < self.low or value > self.high

        return _excludes

    @property
    def width(self) -> float | None:
        if self.low is None or self.high is None:
            return None
        return self.high - self.low

    def to_dict(self) -> dict[str, Any]:
        return {
            "point": self.point,
            "ci_low": self.low,
            "ci_high": self.high,
            "ci_level": self.level,
            "ci_width": self.width,
            "n_resamples": self.n_resamples,
            "n_groups": self.n_groups,
            "n_effective_resamples": self.n_effective,
            "method": self.method,
        }

    def render(self) -> str:
        if not self.is_defined:
            return "undefined"
        return f"{self.point:.3f} [{self.low:.3f}, {self.high:.3f}]"


def cluster_bootstrap(
    scores: Sequence[float],
    labels: Sequence[int],
    groups: Sequence[str],
    metric: MetricFn,
    *,
    n_resamples: int = 2000,
    level: float = 0.95,
    seed: int = 1734,
) -> Interval:
    """Percentile bootstrap over whole groups.

    Resamples that leave the metric undefined -- typically a draw containing only one
    class -- are discarded and counted. If too few survive, the interval is reported as
    undefined rather than computed from a biased remainder.
    """
    if not (len(scores) == len(labels) == len(groups)):
        raise BootstrapError(
            f"lengths differ: {len(scores)} scores, {len(labels)} labels, "
            f"{len(groups)} groups"
        )
    if not scores:
        raise BootstrapError("cannot bootstrap an empty set")
    if not 0.0 < level < 1.0:
        raise BootstrapError(f"level must be in (0, 1), got {level}")

    by_group: dict[str, list[int]] = {}
    for index, group in enumerate(groups):
        by_group.setdefault(group, []).append(index)
    keys = sorted(by_group)

    point = metric(scores, labels)

    if len(keys) < 2:
        # One group: there is nothing to resample over. Say so rather than emit a
        # zero-width interval that would read as perfect precision.
        return Interval(
            point=point,
            low=None,
            high=None,
            level=level,
            n_resamples=0,
            n_groups=len(keys),
            n_effective=0,
            method="cluster percentile bootstrap (not computed: <2 groups)",
        )

    rng = random.Random(seed)
    estimates: list[float] = []
    for _ in range(n_resamples):
        drawn = [keys[rng.randrange(len(keys))] for _ in range(len(keys))]
        indices = [i for key in drawn for i in by_group[key]]
        value = metric(
            [scores[i] for i in indices], [labels[i] for i in indices]
        )
        if value is not None and not math.isnan(value):
            estimates.append(value)

    if len(estimates) < max(20, n_resamples // 10):
        return Interval(
            point=point,
            low=None,
            high=None,
            level=level,
            n_resamples=n_resamples,
            n_groups=len(keys),
            n_effective=len(estimates),
            method=(
                "cluster percentile bootstrap (not computed: too few resamples left the "
                "metric defined -- usually one class dominates)"
            ),
        )

    estimates.sort()
    tail = (1.0 - level) / 2.0
    low = estimates[max(0, int(math.floor(tail * len(estimates))))]
    high = estimates[min(len(estimates) - 1, int(math.ceil((1.0 - tail) * len(estimates))) - 1)]
    return Interval(
        point=point,
        low=low,
        high=high,
        level=level,
        n_resamples=n_resamples,
        n_groups=len(keys),
        n_effective=len(estimates),
    )

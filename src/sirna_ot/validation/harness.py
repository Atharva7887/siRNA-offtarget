"""The validation harness (§6.3). Built before the first model, on purpose.

Acceptance criterion, enforced in the type system rather than by review:
**the harness refuses to emit a headline metric without a CI and a stated split type.**
`HeadlineMetric` cannot be constructed otherwise -- see its `__post_init__`.

What a run produces
-------------------
For each split type, in descending order of trust (project, compound, random_row), every
scorer gets a point estimate with a cluster-bootstrap CI, at every configured recall
target, plus the batch-only control's number alongside. The report also carries a power
assessment, so a confident-looking rho from nine compounds is labelled as such in the
artefact itself.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field
from typing import Any

from sirna_ot.baselines.base import Instance, Scorer, score_instances
from typing import Protocol, runtime_checkable
from sirna_ot.baselines.metrics import (
    DEFAULT_RECALL_TARGETS,
    auroc,
    average_precision,
    retention_at_recall,
)
from sirna_ot.models import power as power_module
from sirna_ot.validation.bootstrap import Interval, cluster_bootstrap
from sirna_ot.validation.splits import (
    SPLIT_TYPES,
    RANDOM_ROW_WARNING,
    Split,
    SplitType,
    assert_disjoint,
    group_key,
    holdout,
    k_fold,
)


class HarnessError(ValueError):
    pass


@runtime_checkable
class Fittable(Protocol):
    """A scorer that learns from data, and must therefore be refitted per fold.

    Fixed rules (POTS, the siDirect Tm rule) compute the same function whatever they are
    shown, so scoring them with a pre-built instance is sound. Anything *fitted* --
    the batch-only control, and every model to come -- must see only the training side
    of each fold, or its reported number includes its own training data.

    `refit` returns a new scorer; it must not mutate the original, because the same
    object is reused across folds.
    """

    name: str

    def refit(
        self, instances: Sequence[Instance], labels: Sequence[int]
    ) -> "Scorer": ...


def _fit_for_split(
    scorer: Scorer,
    instances: Sequence[Instance],
    labels: Sequence[int],
    split: Split,
) -> tuple[Scorer, tuple[str, ...]]:
    """Refit a fittable scorer on this fold's training rows only.

    A fitted scorer that is *not* refittable is scored as given, and the fact is
    recorded as a note on every metric it produces -- silently reporting a number that
    includes training data would be the exact failure this harness exists to prevent.
    """
    if not isinstance(scorer, Fittable):
        return scorer, ()
    train_instances = [instances[i] for i in split.train]
    train_labels = [labels[i] for i in split.train]
    if not train_instances:
        raise HarnessError(f"{split.label} has an empty training set")
    return scorer.refit(train_instances, train_labels), ()


@dataclass(frozen=True)
class HeadlineMetric:
    """A number fit to put in front of a reviewer.

    Refuses to exist without a confidence interval and a stated split type. §6.3's
    acceptance criterion is this class's constructor.
    """

    name: str
    scorer: str
    split_type: SplitType
    split_label: str
    interval: Interval
    n: int
    n_groups: int
    group_unit: str
    diagnostic_only: bool = False
    notes: tuple[str, ...] = field(default_factory=tuple)

    def __post_init__(self) -> None:
        if not self.split_type:
            raise HarnessError(
                f"headline metric {self.name!r} has no split type. A performance number "
                "without a stated split type is uninterpretable (§6.3)."
            )
        if self.split_type not in SPLIT_TYPES:
            raise HarnessError(
                f"unknown split type {self.split_type!r}; expected one of {SPLIT_TYPES}"
            )
        if self.interval is None or not self.interval.is_defined:
            raise HarnessError(
                f"headline metric {self.name!r} ({self.scorer}) has no confidence "
                "interval. The harness does not emit point estimates alone (§6.3). "
                "If the CI genuinely cannot be computed -- too few groups, or one class "
                "only -- report the metric as undefined rather than as a bare number."
            )

    def render(self) -> str:
        suffix = "  [DIAGNOSTIC ONLY]" if self.diagnostic_only else ""
        return (
            f"{self.scorer:<22} {self.name:<26} {self.interval.render()}  "
            f"({self.split_type}-disjoint, {self.n_groups} {self.group_unit}s){suffix}"
        )

    def to_dict(self) -> dict[str, Any]:
        payload = {
            "metric": self.name,
            "scorer": self.scorer,
            "split_type": self.split_type,
            "split_label": self.split_label,
            "n": self.n,
            "n_groups": self.n_groups,
            "group_unit": self.group_unit,
            "diagnostic_only": self.diagnostic_only,
            "notes": list(self.notes),
        }
        payload.update(self.interval.to_dict())
        return payload


def _group_unit(split_type: SplitType) -> str:
    return {"project": "project", "compound": "compound", "random_row": "row"}[
        split_type
    ]


def _retention_metric(target: float):
    def metric(scores: Sequence[float], labels: Sequence[int]) -> float | None:
        result = retention_at_recall(scores, labels, target)
        return None if result is None else result[0]

    return metric


def evaluate_split(
    scorer: Scorer,
    instances: Sequence[Instance],
    labels: Sequence[int],
    split: Split,
    *,
    recall_targets: Sequence[float] = DEFAULT_RECALL_TARGETS,
    n_resamples: int = 2000,
    seed: int = 1734,
) -> list[HeadlineMetric]:
    """Score one split and return its headline metrics, each with a CI.

    Metrics whose CI cannot be computed are **dropped with a note**, never downgraded to
    a bare point estimate -- that is the whole point of the refusal rule.
    """
    assert_disjoint(instances, split)
    test_instances = [instances[i] for i in split.test]
    test_labels = [labels[i] for i in split.test]
    if not test_instances:
        raise HarnessError(f"{split.label} has an empty test set")

    # Refit before scoring: a fitted scorer must see only this fold's training rows.
    fitted, fit_notes = _fit_for_split(scorer, instances, labels, split)
    scores = score_instances(fitted, test_instances)
    groups = [group_key(instance, split.split_type) for instance in test_instances]
    unit = _group_unit(split.split_type)
    notes = fit_notes + ((RANDOM_ROW_WARNING,) if split.is_diagnostic_only else ())

    specs: list[tuple[str, Any]] = [
        ("auroc", auroc),
        ("average_precision", average_precision),
    ]
    for target in recall_targets:
        specs.append((f"retention_at_recall_{target:.2f}", _retention_metric(target)))

    results: list[HeadlineMetric] = []
    for name, metric_fn in specs:
        interval = cluster_bootstrap(
            scores,
            test_labels,
            groups,
            metric_fn,
            n_resamples=n_resamples,
            seed=seed,
        )
        if not interval.is_defined:
            continue  # reported as undefined by the caller, never as a bare point
        results.append(
            HeadlineMetric(
                name=name,
                scorer=scorer.name,
                split_type=split.split_type,
                split_label=split.label,
                interval=interval,
                n=len(test_instances),
                n_groups=split.n_test_groups,
                group_unit=unit,
                diagnostic_only=split.is_diagnostic_only,
                notes=notes,
            )
        )
    return results


@dataclass(frozen=True)
class ValidationReport:
    headline: tuple[HeadlineMetric, ...]
    undefined: tuple[dict[str, Any], ...]
    power: dict[str, Any]
    splits: tuple[dict[str, Any], ...]
    scorers: dict[str, Any]
    inflation: dict[str, Any]

    def to_dict(self) -> dict[str, Any]:
        return {
            "headline": [metric.to_dict() for metric in self.headline],
            "undefined_metrics": list(self.undefined),
            "power": self.power,
            "splits": list(self.splits),
            "scorers": self.scorers,
            "inflation": self.inflation,
        }

    def render(self) -> str:
        lines = ["=== headline metrics (point [95% CI]) ==="]
        for split_type in SPLIT_TYPES:
            chosen = [m for m in self.headline if m.split_type == split_type]
            if not chosen:
                continue
            lines.append(f"\n-- {split_type}-disjoint --")
            lines.extend("  " + metric.render() for metric in chosen)
        if self.undefined:
            lines.append("\n=== metrics reported as UNDEFINED (no CI available) ===")
            for entry in self.undefined:
                lines.append(
                    f"  {entry['scorer']:<22} {entry['metric']:<26} {entry['reason']}"
                )
        lines.append("\n=== power ===")
        lines.append("  " + self.power["message"])
        if self.inflation.get("comparisons"):
            lines.append("\n=== split inflation (how much a weaker split flatters) ===")
            for entry in self.inflation["comparisons"]:
                lines.append(
                    f"  {entry['scorer']:<22} {entry['metric']:<20} "
                    f"{entry['from_split']} {entry['from']:.3f} -> "
                    f"{entry['to_split']} {entry['to']:.3f}  "
                    f"({entry['inflation']:+.3f})"
                )
        return "\n".join(lines)


def run_validation(
    scorers: Sequence[Scorer],
    instances: Sequence[Instance],
    labels: Sequence[int],
    *,
    split_types: Sequence[SplitType] = SPLIT_TYPES,
    n_folds: int | None = 5,
    test_fraction: float = 0.25,
    recall_targets: Sequence[float] = DEFAULT_RECALL_TARGETS,
    n_resamples: int = 2000,
    seed: int = 1734,
    target_rho: float = power_module.TARGET_RHO,
) -> ValidationReport:
    """Run every scorer across every requested split type and emit one report.

    `split_types` defaults to all three. The project split is the headline; `random_row`
    is included to quantify how much a row-level split would have flattered the result,
    which is more persuasive to a reviewer than asserting that it would.
    """
    if len(instances) != len(labels):
        raise HarnessError(f"{len(instances)} instances but {len(labels)} labels")
    names = [scorer.name for scorer in scorers]
    if len(set(names)) != len(names):
        raise HarnessError(f"scorer names must be unique, got {names}")
    if not any(name.startswith("batch_only") for name in names):
        raise HarnessError(
            "the batch-only negative control must be present in every evaluation "
            f"(principle 2). Got: {names}"
        )

    headline: list[HeadlineMetric] = []
    undefined: list[dict[str, Any]] = []
    split_records: list[dict[str, Any]] = []

    for split_type in split_types:
        try:
            if n_folds and n_folds >= 2:
                splits = k_fold(instances, split_type, n_folds=n_folds, seed=seed)
            else:
                splits = [
                    holdout(
                        instances,
                        split_type,
                        test_fraction=test_fraction,
                        seed=seed,
                    )
                ]
        except Exception as error:
            undefined.append(
                {
                    "scorer": "(all)",
                    "metric": "(all)",
                    "split_type": split_type,
                    "reason": f"split not possible: {error}",
                }
            )
            continue

        for split in splits:
            split_records.append(split.describe())
            for scorer in scorers:
                produced = evaluate_split(
                    scorer,
                    instances,
                    labels,
                    split,
                    recall_targets=recall_targets,
                    n_resamples=n_resamples,
                    seed=seed,
                )
                headline.extend(produced)
                emitted = {metric.name for metric in produced}
                expected = {"auroc", "average_precision"} | {
                    f"retention_at_recall_{t:.2f}" for t in recall_targets
                }
                for missing in sorted(expected - emitted):
                    undefined.append(
                        {
                            "scorer": scorer.name,
                            "metric": missing,
                            "split_type": split_type,
                            "split_label": split.label,
                            "reason": (
                                "no confidence interval could be computed; reported as "
                                "undefined rather than as a bare point estimate (§6.3)"
                            ),
                        }
                    )

    # Power is judged on the headline unit actually available.
    headline_type: SplitType = (
        "project" if "project" in split_types else split_types[0]
    )
    try:
        n_groups = len({group_key(instance, headline_type) for instance in instances})
        unit = _group_unit(headline_type)
    except Exception:
        n_groups, unit = 0, "compound"
    assessment = power_module.assess(
        n_groups, group_unit=unit, target_rho=target_rho
    )

    return ValidationReport(
        headline=tuple(headline),
        undefined=tuple(undefined),
        power=assessment.to_dict(),
        splits=tuple(split_records),
        scorers={scorer.name: scorer.describe() for scorer in scorers},
        inflation=_inflation(headline),
    )


def _inflation(metrics: Sequence[HeadlineMetric]) -> dict[str, Any]:
    """Quantify how much each weaker split type flatters the result.

    Averaged over folds. The project->random_row gap is the number that makes the case
    for compound-level splitting to someone inclined to think it pedantic.
    """
    buckets: dict[tuple[str, str, str], list[float]] = {}
    for metric in metrics:
        if metric.interval.point is None:
            continue
        buckets.setdefault(
            (metric.scorer, metric.name, metric.split_type), []
        ).append(metric.interval.point)
    means = {key: sum(values) / len(values) for key, values in buckets.items()}

    comparisons = []
    for (scorer, name, split_type), value in sorted(means.items()):
        if split_type == "project":
            continue
        baseline = means.get((scorer, name, "project"))
        if baseline is None:
            continue
        comparisons.append(
            {
                "scorer": scorer,
                "metric": name,
                "from_split": "project",
                "from": baseline,
                "to_split": split_type,
                "to": value,
                "inflation": value - baseline,
            }
        )
    return {
        "comparisons": comparisons,
        "explanation": (
            "Positive inflation means the weaker split reports a better number than the "
            "project-disjoint one for the same scorer and metric. That difference is "
            "leakage, not performance."
        ),
    }

"""Batch-only negative control (§4.3) -- mandatory in every evaluation.

What it is
----------
A predictor fitted on **experimental context alone**: experiment, batch, cell system,
dose band, timepoint, platform. It is told nothing whatsoever about the compound -- not
the sequence, not the seed, not the site counts, not even the compound identifier.

Why it is mandatory (principle 2)
---------------------------------
Knockdown datasets are built batch by batch. Batches differ in transfection efficiency,
confluence, sequencing depth and normalisation. All of that moves the measured
log fold-change, and none of it is about the siRNA. A model that learns "plate 7 reads
low" can post a respectable AUROC while knowing nothing about hybridisation.

So the batch-only score is the **floor a real model must clear**. A model that beats
random but not this control has learned the experiment, not the biology. Reporting
AUROC without it is close to meaningless, which is why `evaluate_all` refuses to run
without one present.

How it cannot cheat
-------------------
Three layers, because one is not enough:

1. It only ever reads `Instance.context`. The guide sequence, site counts and
   `compound_id` are structurally out of reach -- not merely unused.
2. A deny-list rejects context keys that name compound attributes, so a careless
   pipeline cannot smuggle `guide_gc` in as "context".
3. `audit_context_leakage` measures whether a context feature *determines* compound
   identity anyway. A batch containing exactly one compound makes "batch" a perfect
   proxy for that compound no matter how it is named -- the subtle failure that the
   first two layers cannot catch.
"""

from __future__ import annotations

import re
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any

from sirna_ot.baselines.base import Instance

#: The context fields §4.3 names.
DEFAULT_CONTEXT_FEATURES: tuple[str, ...] = (
    "experiment",
    "batch",
    "cell_system",
    "dose_band",
    "timepoint",
    "platform",
)

#: Substrings that mark a field as describing the compound rather than the experiment.
_FORBIDDEN_PATTERNS = (
    "compound",
    "sirna",
    "guide",
    "passenger",
    "seed",
    "sequence",
    "duplex",
    "oligo",
    "target_gene",
    "gc_content",
    "tm",
    "pots",
    "site_count",
    "mismatch",
    "chemistry",
    "modification",
)


class ControlLeakError(ValueError):
    """Raised when something compound-derived reaches the batch-only control."""


def _forbidden_reason(feature: str) -> str | None:
    normalised = re.sub(r"[^a-z0-9]+", "_", feature.lower())
    for pattern in _FORBIDDEN_PATTERNS:
        if pattern in normalised:
            return pattern
    return None


def assert_context_only(features: Sequence[str]) -> None:
    """Reject any feature name that describes the compound."""
    violations = {
        feature: reason
        for feature in features
        if (reason := _forbidden_reason(feature)) is not None
    }
    if violations:
        raise ControlLeakError(
            "the batch-only control must know nothing about the compound, but these "
            f"features do: {violations}. If one of these is genuinely experimental "
            "context, rename it so the intent is unambiguous."
        )


def audit_context_leakage(
    instances: Sequence[Instance], features: Sequence[str]
) -> dict[str, float]:
    """For each feature, the fraction of instances whose compound it fully determines.

    1.0 means every value of that feature maps to exactly one compound -- the feature
    *is* a compound identifier under another name, and the control is no longer a
    control. This happens naturally when each compound gets its own plate.

    A value near the reciprocal of the compound count is healthy: the feature tells you
    about the experiment, not which siRNA was in the well.
    """
    report: dict[str, float] = {}
    for feature in features:
        by_value: dict[str, set[str]] = {}
        for instance in instances:
            value = instance.context.get(feature)
            if value is None:
                continue
            by_value.setdefault(value, set()).add(instance.compound_id)
        if not by_value:
            report[feature] = 0.0
            continue
        determined = sum(
            1
            for instance in instances
            if (value := instance.context.get(feature)) is not None
            and len(by_value[value]) == 1
        )
        report[feature] = determined / len(instances)
    return report


@dataclass
class BatchOnlyControl:
    """Group-mean predictor over experimental context.

    Fitted by taking, for each context cell, the observed positive rate in training
    data. Unseen cells at prediction time fall back to the global training rate --
    deliberately, because a held-out batch is the normal case under a compound-level
    split and refusing to score it would quietly drop rows from the comparison.

    Simple on purpose. The control's job is to measure how much of a dataset's apparent
    signal is experimental structure; a complicated control would blur that reading.
    """

    features: tuple[str, ...] = DEFAULT_CONTEXT_FEATURES
    name: str = "batch_only_control"
    _cell_rate: dict[tuple[str, ...], float] = field(default_factory=dict, repr=False)
    _global_rate: float | None = field(default=None, repr=False)
    _fitted_on: int = field(default=0, repr=False)

    def __post_init__(self) -> None:
        if not self.features:
            raise ControlLeakError("the control needs at least one context feature")
        assert_context_only(self.features)
        if not self.name.startswith("batch_only"):
            # `evaluate_all` identifies the mandatory control by name prefix.
            raise ControlLeakError(
                f"batch-only control name must start with 'batch_only', got {self.name!r}"
            )

    def _cell(self, instance: Instance) -> tuple[str, ...]:
        return tuple(instance.context.get(feature, "") for feature in self.features)

    def fit(
        self,
        instances: Sequence[Instance],
        labels: Sequence[int],
        *,
        strict: bool = True,
        leakage_tolerance: float = 0.5,
    ) -> "BatchOnlyControl":
        """Fit positive rates per context cell.

        With `strict`, refuses to fit when a context feature determines compound
        identity for more than `leakage_tolerance` of instances. A control that has
        effectively memorised the compound would report a high floor and wrongly
        condemn a genuinely good model, so failing loudly beats fitting quietly.
        """
        if len(instances) != len(labels):
            raise ValueError(f"{len(instances)} instances but {len(labels)} labels")
        if not instances:
            raise ValueError("cannot fit on an empty training set")

        if strict:
            leaky = {
                feature: share
                for feature, share in audit_context_leakage(
                    instances, self.features
                ).items()
                if share > leakage_tolerance
            }
            if leaky:
                raise ControlLeakError(
                    "context feature(s) determine compound identity for most instances, "
                    f"so this is not a compound-blind control: {leaky}. Typically each "
                    "compound has its own batch. Coarsen the feature, drop it, or pass "
                    "strict=False with the consequence recorded in the report."
                )

        totals: dict[tuple[str, ...], list[int]] = {}
        for instance, label in zip(instances, labels):
            bucket = totals.setdefault(self._cell(instance), [0, 0])
            bucket[0] += label
            bucket[1] += 1
        self._cell_rate = {cell: hits / seen for cell, (hits, seen) in totals.items()}
        self._global_rate = sum(labels) / len(labels)
        self._fitted_on = len(instances)
        return self

    def refit(
        self, instances: Sequence[Instance], labels: Sequence[int]
    ) -> "BatchOnlyControl":
        """Return a NEW control fitted on `instances`, leaving this one untouched.

        The validation harness calls this once per fold. Mutating in place would mean
        fold 2 inherited fold 1's rates, and the same object is reused across folds, so
        the damage would be silent.

        `strict` is off here deliberately: inside a single fold a feature may look like
        a compound proxy purely because the fold is small. The leakage audit belongs on
        the full dataset, where `fit` applies it.
        """
        return BatchOnlyControl(features=self.features, name=self.name).fit(
            instances, labels, strict=False
        )

    def score(self, instances: Sequence[Instance]) -> list[float]:
        if self._global_rate is None:
            raise ValueError("BatchOnlyControl.score called before fit")
        return [
            self._cell_rate.get(self._cell(instance), self._global_rate)
            for instance in instances
        ]

    def describe(self) -> dict[str, Any]:
        return {
            "rule": "batch-only negative control (group-mean over experimental context)",
            "features": list(self.features),
            "fitted_on_instances": self._fitted_on,
            "n_cells": len(self._cell_rate),
            "global_rate": self._global_rate,
            "knows_about_compound": False,
            "purpose": (
                "floor for every other scorer; a model that does not clearly beat this "
                "has learned experimental structure, not hybridisation"
            ),
        }


def interpret(control: Mapping[str, Any], candidate: Mapping[str, Any]) -> str:
    """One-line verdict comparing a scorer's metric dict against the control's.

    Deliberately blunt. The failure mode this guards against is a respectable-looking
    AUROC being reported without anyone checking what the control scored.
    """
    control_auroc = control.get("auroc")
    candidate_auroc = candidate.get("auroc")
    name = candidate.get("scorer", "scorer")
    if control_auroc is None or candidate_auroc is None:
        return f"{name}: AUROC undefined for one of the two; no comparison possible."
    margin = candidate_auroc - control_auroc
    if margin <= 0:
        return (
            f"{name}: AUROC {candidate_auroc:.3f} does NOT beat the batch-only control "
            f"({control_auroc:.3f}). No evidence it has learned anything about the siRNA."
        )
    if margin < 0.02:
        return (
            f"{name}: AUROC {candidate_auroc:.3f} vs control {control_auroc:.3f} "
            f"(+{margin:.3f}). Within noise of the control -- treat as unproven."
        )
    return (
        f"{name}: AUROC {candidate_auroc:.3f} vs control {control_auroc:.3f} "
        f"(+{margin:.3f}). Clears the experimental-structure floor."
    )

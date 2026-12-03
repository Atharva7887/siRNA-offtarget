"""Construct baselines from config, and run the standard comparison.

Keeps the scorer modules free of config imports so they stay directly unit-testable
with plain values, matching how `seed.py` and `align.py` are kept free of I/O.
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import Any

from sirna_ot.baselines.base import Instance, Scorer, evaluate_all
from sirna_ot.baselines.batch_only import BatchOnlyControl, interpret
from sirna_ot.baselines.metrics import MetricResult
from sirna_ot.baselines.sidirect import SeedTmRule, SiDirectConfig, SiDirectRule
from sirna_ot.baselines.sispotr import PotsRule, PotsWeights
from sirna_ot.config import Config


def sidirect_config(config: Config) -> SiDirectConfig:
    section = config.baselines.sidirect
    start, end = section.specificity_window
    return SiDirectConfig(
        seed_start=section.seed_start,
        seed_end=section.seed_end,
        strand_concentration=section.strand_concentration_m,
        tm_threshold_c=section.tm_threshold_c,
        tm_threshold_provenance=section.tm_threshold_provenance,
        specificity_window=(start, end),
        min_mismatches=section.min_mismatches,
    )


def pots_weights(config: Config) -> PotsWeights:
    section = config.baselines.sispotr
    return PotsWeights(
        weights=dict(section.weights), provenance=section.weights_provenance
    )


def build_batch_only(
    config: Config,
    instances: Sequence[Instance],
    labels: Sequence[int],
    *,
    strict: bool = True,
) -> BatchOnlyControl:
    section = config.baselines.batch_only
    return BatchOnlyControl(features=tuple(section.features)).fit(
        instances,
        labels,
        strict=strict,
        leakage_tolerance=section.leakage_tolerance,
    )


def build_sequence_baselines(config: Config) -> list[Scorer]:
    """The two published rules. The control is built separately: it must be fitted."""
    rule_config = sidirect_config(config)
    return [
        SeedTmRule(config=rule_config),
        SiDirectRule(config=rule_config),
        PotsRule(weights=pots_weights(config)),
    ]


def run_baseline_comparison(
    config: Config,
    train_instances: Sequence[Instance],
    train_labels: Sequence[int],
    test_instances: Sequence[Instance],
    test_labels: Sequence[int],
    *,
    split: str,
    split_unit: str = "compound",
    strict_control: bool = True,
) -> dict[str, Any]:
    """Fit the control on train, score everything on test, emit one report.

    The split must already respect principle 1 -- compound or project level, never
    random rows. This function checks the easy half of that and refuses when a compound
    appears on both sides, which is the mistake that silently inflates every number
    downstream. It cannot check project-level leakage, which needs metadata this layer
    does not see.
    """
    train_groups = {instance.group for instance in train_instances}
    test_groups = {instance.group for instance in test_instances}
    overlap = train_groups & test_groups
    if overlap:
        raise ValueError(
            "the same compound appears in train and test, so this is a row-level "
            f"split (principle 1): {sorted(overlap)[:10]}"
        )

    control = build_batch_only(
        config, train_instances, train_labels, strict=strict_control
    )
    scorers = [*build_sequence_baselines(config), control]
    results = evaluate_all(
        scorers,
        test_instances,
        test_labels,
        split=split,
        split_unit=split_unit,
        recall_targets=config.baselines.recall_targets,
    )
    by_name = {result.scorer: result for result in results}
    control_payload = by_name[control.name].to_dict()

    return {
        "split": split,
        "split_unit": split_unit,
        "n_train": len(train_instances),
        "n_test": len(test_instances),
        "n_train_groups": len(train_groups),
        "n_test_groups": len(test_groups),
        "scorers": {
            scorer.name: scorer.describe()
            for scorer in scorers
        },
        "metrics": {name: result.to_dict() for name, result in sorted(by_name.items())},
        "verdicts": [
            interpret(control_payload, by_name[scorer.name].to_dict())
            for scorer in scorers
            if scorer.name != control.name
        ],
    }


def results_to_dict(results: Sequence[MetricResult]) -> dict[str, Any]:
    return {result.scorer: result.to_dict() for result in results}

"""Metric definitions, with ties as the main subject.

Tied scores are not an edge case here: two of the three Phase-2 baselines produce them
by construction. Every tie test below corresponds to a way a worthless scorer could be
made to look informative.
"""

from __future__ import annotations

import pytest

from sirna_ot.baselines.metrics import (
    MetricError,
    auroc,
    average_precision,
    evaluate,
    retention_at_recall,
)


# --------------------------------------------------------------------------- #
# AUROC
# --------------------------------------------------------------------------- #


def test_perfect_separation():
    assert auroc([0.1, 0.2, 0.8, 0.9], [0, 0, 1, 1]) == pytest.approx(1.0)


def test_perfectly_wrong():
    assert auroc([0.9, 0.8, 0.2, 0.1], [0, 0, 1, 1]) == pytest.approx(0.0)


def test_constant_scorer_gets_exactly_one_half():
    """The single most important test in this file.

    A scorer that returns one constant knows nothing. Rank code that breaks ties by
    input order will return something other than 0.5 here -- and since the labels in a
    real dataset are not shuffled, that something is usually flattering.
    """
    assert auroc([1.0] * 6, [1, 1, 1, 0, 0, 0]) == pytest.approx(0.5)
    assert auroc([1.0] * 6, [1, 0, 1, 0, 1, 0]) == pytest.approx(0.5)
    # Ordering the labels adversarially must not move it.
    assert auroc([1.0] * 6, [0, 0, 0, 1, 1, 1]) == pytest.approx(0.5)


def test_partial_ties_are_averaged_not_ordered():
    """One tied pair counts half a comparison, and input order cannot change it.

    Four (positive, negative) pairs: (0.9, 0.5), (0.9, 0.1), (0.5, 0.5), (0.5, 0.1).
    Three are clean wins, the tied one is worth 0.5 -> 3.5 / 4 = 0.875.

    The second assertion swaps which of the two tied instances is the positive. A
    tie-break by input order would move the result; averaging leaves it alone.
    """
    assert auroc([0.9, 0.5, 0.5, 0.1], [1, 1, 0, 0]) == pytest.approx(0.875)
    assert auroc([0.9, 0.5, 0.5, 0.1], [1, 0, 1, 0]) == pytest.approx(0.875)


def test_auroc_is_none_when_a_class_is_missing():
    # Undefined, not 0.5. Returning a number here would be a fabrication.
    assert auroc([0.1, 0.2, 0.3], [0, 0, 0]) is None
    assert auroc([0.1, 0.2, 0.3], [1, 1, 1]) is None


def test_label_validation():
    with pytest.raises(MetricError, match="labels must be"):
        auroc([0.1, 0.2], [0, 2])
    with pytest.raises(MetricError, match="scores but"):
        auroc([0.1, 0.2], [0])
    with pytest.raises(MetricError, match="empty"):
        auroc([], [])


# --------------------------------------------------------------------------- #
# Average precision
# --------------------------------------------------------------------------- #


def test_average_precision_perfect():
    assert average_precision([0.9, 0.8, 0.2, 0.1], [1, 1, 0, 0]) == pytest.approx(1.0)


def test_average_precision_of_constant_scorer_is_the_base_rate():
    # Everything is selected at once, so precision is the prevalence throughout.
    assert average_precision([1.0] * 4, [1, 1, 0, 0]) == pytest.approx(0.5)
    assert average_precision([1.0] * 5, [1, 0, 0, 0, 0]) == pytest.approx(0.2)


# --------------------------------------------------------------------------- #
# Retention at fixed recall -- the commercial number
# --------------------------------------------------------------------------- #


def test_perfect_scorer_retains_only_the_positives():
    scores = [0.9, 0.8, 0.2, 0.1]
    labels = [1, 1, 0, 0]
    retained, _ = retention_at_recall(scores, labels, 1.0)
    assert retained == pytest.approx(0.5)  # 2 of 4


def test_constant_scorer_retains_everything():
    """A scorer that cannot rank cannot reduce the candidate list. Retention 1.0."""
    retained, _ = retention_at_recall([1.0] * 10, [1] + [0] * 9, 0.9)
    assert retained == pytest.approx(1.0)


def test_a_threshold_cannot_split_a_tied_group():
    # The positive is tied with three negatives. Reaching it costs all four.
    scores = [0.5, 0.5, 0.5, 0.5, 0.1]
    labels = [1, 0, 0, 0, 0]
    retained, threshold = retention_at_recall(scores, labels, 1.0)
    assert retained == pytest.approx(4 / 5)
    assert threshold == 0.5


def test_retention_is_none_without_positives():
    assert retention_at_recall([0.1, 0.2], [0, 0], 0.9) is None


def test_recall_target_is_validated():
    with pytest.raises(MetricError, match="recall target"):
        retention_at_recall([0.1, 0.2], [1, 0], 1.5)
    with pytest.raises(MetricError, match="recall target"):
        retention_at_recall([0.1, 0.2], [1, 0], 0.0)


def test_lower_recall_targets_never_need_more_candidates():
    scores = [0.9, 0.85, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.15, 0.1]
    labels = [1, 0, 1, 0, 1, 0, 1, 0, 1, 0]
    at90, _ = retention_at_recall(scores, labels, 0.90)
    at99, _ = retention_at_recall(scores, labels, 0.99)
    assert at90 <= at99


# --------------------------------------------------------------------------- #
# The metric object
# --------------------------------------------------------------------------- #


def test_evaluate_emits_a_complete_comparable_object():
    result = evaluate(
        [0.9, 0.8, 0.2, 0.1],
        [1, 1, 0, 0],
        scorer="demo",
        split="holdout",
        split_unit="compound",
        groups=["c1", "c1", "c2", "c2"],
    )
    assert result.scorer == "demo"
    assert result.n == 4
    assert result.n_positive == 2
    assert result.n_groups == 2
    assert result.positive_rate == pytest.approx(0.5)
    assert result.auroc == pytest.approx(1.0)
    assert set(result.retention_at_recall) == {"0.90", "0.95", "0.99"}


def test_constant_scorer_is_called_out_in_notes():
    result = evaluate(
        [1.0] * 4, [1, 1, 0, 0], scorer="flat", split="holdout", split_unit="compound"
    )
    assert result.distinct_scores == 1
    assert any("single constant value" in note for note in result.notes)
    assert result.auroc == pytest.approx(0.5)


def test_metric_dict_is_json_ready():
    import json

    result = evaluate(
        [0.9, 0.1], [1, 0], scorer="demo", split="holdout", split_unit="compound"
    )
    # Must survive canonical_json's round trip without custom encoders.
    assert json.loads(json.dumps(result.to_dict()))["scorer"] == "demo"

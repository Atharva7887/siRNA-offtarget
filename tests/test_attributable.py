"""The recall ceiling (Phase 3.5 follow-up).

These tests pin down the one property that makes the quantity worth reporting: it is
computed from **rates only**, so it never assigns attribution to an individual
transcript and never uses the scored feature to define the label.
"""

from __future__ import annotations

import pytest

from sirna_ot.labels.attributable import attributable_fraction, reduction_curve
from sirna_ot.labels.de import DeThresholds, ExpressionStrata
from sirna_ot.labels.records import Condition, LabelError, Measurement

HEPG2 = Condition(cell_system="hepg2")


def _rows(spec, *, compound="C1", baseline_cycle=(10.0, 20.0, 30.0, 40.0)):
    """`spec` is a list of (exposed, down) pairs."""
    out = []
    for index, (_exposed, down) in enumerate(spec):
        out.append(
            Measurement(
                compound_id=compound,
                condition=HEPG2,
                transcript_id=f"NM_{compound}_{index:05d}",
                log2fc=-1.5 if down else 0.01,
                padj=0.001 if down else 0.9,
                baseline_expression=baseline_cycle[index % len(baseline_cycle)],
            )
        )
    return out


def _evidence(spec, measurements):
    return {
        (m.compound_id, m.transcript_id): exposed
        for m, (exposed, _down) in zip(measurements, spec)
    }


def test_a_planted_risk_ratio_is_recovered():
    """Exposed 20% down, unexposed 5% down -> RR 4, AF 75%."""
    spec = []
    for i in range(400):
        spec.append((True, i < 80))        # 400 exposed, 80 down  = 20%
    for i in range(400):
        spec.append((False, i < 20))       # 400 unexposed, 20 down = 5%
    measurements = _rows(spec)
    evidence = _evidence(spec, measurements)

    result = attributable_fraction(
        measurements,
        evidence,
        DeThresholds(),
        strata=ExpressionStrata(n_bins=1, edges=()),
        n_bootstrap=0,
    )
    assert result.risk_ratio == pytest.approx(4.0, rel=1e-6)
    assert result.attributable_fraction_exposed == pytest.approx(0.75, rel=1e-6)
    # 80 of 100 positives are exposed; 75% of those are attributable -> 60%.
    assert result.population_attributable_fraction == pytest.approx(0.60, rel=1e-6)
    assert result.recall_ceiling == result.population_attributable_fraction


def test_evidence_that_perfectly_separates_gives_a_ceiling_of_its_positive_share():
    """Every down-call exposed, none unexposed: AF is 1, so the ceiling is 100%."""
    spec = [(True, i < 50) for i in range(200)] + [(False, False) for _ in range(200)]
    measurements = _rows(spec)
    result = attributable_fraction(
        measurements,
        _evidence(spec, measurements),
        DeThresholds(),
        strata=ExpressionStrata(n_bins=1, edges=()),
        n_bootstrap=0,
    )
    assert result.attributable_fraction_exposed == pytest.approx(1.0)
    assert result.population_attributable_fraction == pytest.approx(1.0)


def test_useless_evidence_yields_no_attributable_recall():
    """Same down-rate either way: RR 1, nothing is attributable, and it says so."""
    spec = [(True, i < 20) for i in range(200)] + [(False, i < 20) for i in range(200)]
    measurements = _rows(spec)
    result = attributable_fraction(
        measurements,
        _evidence(spec, measurements),
        DeThresholds(),
        strata=ExpressionStrata(n_bins=1, edges=()),
        n_bootstrap=0,
    )
    assert result.risk_ratio == pytest.approx(1.0)
    assert result.population_attributable_fraction == pytest.approx(0.0)
    assert any("no detectable excess risk" in note for note in result.notes)


def test_the_ceiling_is_capped_at_one():
    spec = [(True, True) for _ in range(50)] + [(False, False) for _ in range(50)]
    measurements = _rows(spec)
    result = attributable_fraction(
        measurements,
        _evidence(spec, measurements),
        DeThresholds(),
        strata=ExpressionStrata(n_bins=1, edges=()),
        n_bootstrap=0,
    )
    assert 0.0 <= result.population_attributable_fraction <= 1.0


def test_a_pair_absent_from_the_evidence_map_counts_as_unexposed():
    spec = [(True, True)] * 20 + [(False, False)] * 20
    measurements = _rows(spec)
    partial = {
        key: value
        for key, value in _evidence(spec, measurements).items()
        if value  # only the exposed pairs are listed
    }
    full = attributable_fraction(
        measurements, _evidence(spec, measurements), DeThresholds(),
        strata=ExpressionStrata(n_bins=1, edges=()), n_bootstrap=0,
    )
    partial_result = attributable_fraction(
        measurements, partial, DeThresholds(),
        strata=ExpressionStrata(n_bins=1, edges=()), n_bootstrap=0,
    )
    assert partial_result.n_exposed == full.n_exposed


def test_on_target_rows_are_excluded():
    spec = [(True, True)] * 10 + [(False, False)] * 10
    measurements = _rows(spec)
    flagged = [
        Measurement(
            compound_id=m.compound_id,
            condition=m.condition,
            transcript_id=m.transcript_id,
            log2fc=m.log2fc,
            padj=m.padj,
            baseline_expression=m.baseline_expression,
            is_on_target=(index == 0),
        )
        for index, m in enumerate(measurements)
    ]
    result = attributable_fraction(
        flagged,
        _evidence(spec, measurements),
        DeThresholds(),
        strata=ExpressionStrata(n_bins=1, edges=()),
        n_bootstrap=0,
    )
    assert result.n_rows == len(measurements) - 1


def test_bootstrap_interval_is_clustered_on_the_compound():
    """Transcripts within a compound share a guide and are not independent."""
    spec_a = [(True, i < 40) for i in range(200)] + [(False, i < 10) for i in range(200)]
    spec_b = [(True, i < 30) for i in range(200)] + [(False, i < 12) for i in range(200)]
    measurements = _rows(spec_a, compound="C1") + _rows(spec_b, compound="C2")
    evidence = {}
    evidence.update(_evidence(spec_a, _rows(spec_a, compound="C1")))
    evidence.update(_evidence(spec_b, _rows(spec_b, compound="C2")))

    result = attributable_fraction(
        measurements,
        evidence,
        DeThresholds(),
        strata=ExpressionStrata(n_bins=1, edges=()),
        n_bootstrap=50,
    )
    # Two clusters is below the minimum for a meaningful interval, so none is claimed.
    assert result.paf_interval is None
    assert result.population_attributable_fraction is not None


def test_empty_input_fails_loudly():
    with pytest.raises(LabelError):
        attributable_fraction([], {}, DeThresholds())


# ---------------------------------------------------------------------------
# reduction curve
# ---------------------------------------------------------------------------


def test_reduction_curve_reports_retention_and_fold():
    # 10 items, positives ranked first: 50% recall needs 1 of 2 positives.
    scores = [10.0, 9.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0]
    labels = [1, 1, 0, 0, 0, 0, 0, 0, 0, 0]
    rows = reduction_curve(scores, labels, [0.5, 1.0])
    assert rows[0]["candidates_kept"] == 1
    assert rows[0]["retention"] == pytest.approx(0.1)
    assert rows[0]["reduction_fold"] == pytest.approx(10.0)
    assert rows[1]["candidates_kept"] == 2


def test_reduction_curve_with_positives_at_the_bottom_retains_everything():
    """The arithmetic behind retention 1.000: ties at the floor cannot be discarded."""
    scores = [1.0] * 5 + [0.0] * 5
    labels = [0, 0, 0, 0, 0, 1, 1, 1, 1, 1]
    rows = reduction_curve(scores, labels, [0.9])
    assert rows[0]["retention"] == pytest.approx(1.0)
    assert rows[0]["reduction_fold"] == pytest.approx(1.0)


def test_reduction_curve_needs_positives():
    with pytest.raises(LabelError):
        reduction_curve([1.0, 2.0], [0, 0], [0.5])

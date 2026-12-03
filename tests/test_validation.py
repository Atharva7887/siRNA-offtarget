"""The validation harness (§6.3).

The acceptance criterion -- "refuses to emit a headline metric without a CI and a stated
split type" -- is exercised directly in `TestRefusalRule`.
"""

from __future__ import annotations

import pytest

from sirna_ot.baselines.base import Instance
from sirna_ot.baselines.batch_only import BatchOnlyControl
from sirna_ot.baselines.metrics import auroc
from sirna_ot.baselines.sidirect import SeedTmRule
from sirna_ot.baselines.sispotr import PotsRule
from sirna_ot.models import power
from sirna_ot.validation.bootstrap import BootstrapError, Interval, cluster_bootstrap
from sirna_ot.validation.calibration import (
    CalibrationError,
    reliability_diagram,
)
from sirna_ot.validation.harness import (
    HarnessError,
    HeadlineMetric,
    run_validation,
)
from sirna_ot.validation.lockfile import (
    HeldOutLock,
    HeldOutLockError,
    fingerprint,
)
from sirna_ot.validation.splits import (
    SplitError,
    assert_disjoint,
    group_key,
    holdout,
    k_fold,
    nested_cv,
)

GUIDE = "ATACGCGCGCATCTGACTGTA"


def make(compound, transcript, project=None, **kwargs):
    return Instance(
        compound_id=compound,
        transcript_id=transcript,
        guide=kwargs.pop("guide", GUIDE),
        project_id=project,
        **kwargs,
    )


def dataset(n_projects=4, compounds_per_project=3, transcripts=6):
    instances, labels = [], []
    for p in range(n_projects):
        for c in range(compounds_per_project):
            compound = f"P{p}-C{c}"
            for t in range(transcripts):
                instances.append(
                    make(
                        compound,
                        f"{compound}-T{t}",
                        project=f"P{p}",
                        site_counts={"8mer": t, "6mer": 2 * t},
                        context={"batch": f"b{t % 2}", "platform": "rnaseq"},
                    )
                )
                labels.append(1 if t % 2 else 0)
    return instances, labels


# --------------------------------------------------------------------------- #
# Splits
# --------------------------------------------------------------------------- #


def test_project_split_requires_a_project_id():
    """Defaulting to compound would silently inflate the headline number."""
    instances = [make("c1", "t1"), make("c2", "t2")]
    with pytest.raises(SplitError, match="has no project_id"):
        holdout(instances, "project")


def test_compound_split_works_without_project_ids():
    instances = [make("c1", "t1"), make("c2", "t2")]
    split = holdout(instances, "compound", test_fraction=0.5)
    assert split.n_train_groups == 1
    assert split.n_test_groups == 1


def test_holdout_keeps_whole_groups_together():
    instances, _ = dataset()
    split = holdout(instances, "project", test_fraction=0.25)
    assert_disjoint(instances, split)
    train_projects = {instances[i].project_id for i in split.train}
    test_projects = {instances[i].project_id for i in split.test}
    assert not (train_projects & test_projects)


def test_a_project_split_is_also_compound_disjoint():
    """Implied by nesting -- worth asserting, since it is the reason project is stricter."""
    instances, _ = dataset()
    split = holdout(instances, "project")
    assert_disjoint(instances, split, "compound")


def test_a_compound_split_is_usually_not_project_disjoint():
    """The point of making project the headline."""
    instances, _ = dataset()
    split = holdout(instances, "compound", test_fraction=0.5)
    with pytest.raises(SplitError, match="not disjoint"):
        assert_disjoint(instances, split, "project")


def test_splits_are_deterministic_and_order_independent():
    instances, _ = dataset()
    first = holdout(instances, "project", seed=7)
    second = holdout(instances, "project", seed=7)
    assert first.train == second.train and first.test == second.test
    # Reversing the input must not change which groups are held out.
    reversed_instances = list(reversed(instances))
    third = holdout(reversed_instances, "project", seed=7)
    assert {reversed_instances[i].project_id for i in third.test} == {
        instances[i].project_id for i in first.test
    }


def test_different_seeds_give_different_splits():
    instances, _ = dataset(n_projects=8)
    a = holdout(instances, "project", seed=1)
    b = holdout(instances, "project", seed=2)
    assert a.test != b.test


def test_k_fold_covers_every_row_exactly_once():
    instances, _ = dataset()
    splits = k_fold(instances, "project", n_folds=4)
    seen = [i for split in splits for i in split.test]
    assert sorted(seen) == list(range(len(instances)))


def test_k_fold_refuses_more_folds_than_groups():
    instances, _ = dataset(n_projects=3)
    with pytest.raises(SplitError, match="cannot make 5 folds"):
        k_fold(instances, "project", n_folds=5)


def test_random_row_split_is_flagged_as_diagnostic_only():
    instances, _ = dataset()
    split = holdout(instances, "random_row")
    assert split.is_diagnostic_only
    assert "inflated" in split.describe()["warning"]


def test_random_row_split_puts_the_same_compound_on_both_sides():
    """Exactly why it is diagnostic only."""
    instances, _ = dataset()
    split = holdout(instances, "random_row", test_fraction=0.5)
    train = {instances[i].compound_id for i in split.train}
    test = {instances[i].compound_id for i in split.test}
    assert train & test


# --- nested CV ------------------------------------------------------------- #


def test_nested_cv_inner_folds_never_see_the_outer_test_set():
    """Hyperparameter selection leaking into the headline metric is invisible in output."""
    instances, _ = dataset(n_projects=6)
    nested = nested_cv(instances, "project", outer_folds=3, inner_folds=2)
    assert len(nested) == 3
    for node in nested:
        outer_test = {group_key(instances[i], "project") for i in node.outer.test}
        for inner in node.inner:
            inner_groups = {
                group_key(instances[i], "project")
                for i in (*inner.train, *inner.test)
            }
            assert not (inner_groups & outer_test)


def test_nested_cv_inner_indices_are_in_original_index_space():
    """Leaving them relative to the training subset is a silent off-by-everything bug."""
    instances, _ = dataset(n_projects=6)
    nested = nested_cv(instances, "project", outer_folds=3, inner_folds=2)
    for node in nested:
        outer_train = set(node.outer.train)
        for inner in node.inner:
            assert set(inner.train) <= outer_train
            assert set(inner.test) <= outer_train
            assert max((*inner.train, *inner.test)) < len(instances)


# --------------------------------------------------------------------------- #
# Cluster bootstrap
# --------------------------------------------------------------------------- #


def test_cluster_bootstrap_produces_an_interval_containing_the_point():
    scores = [0.9, 0.8, 0.7, 0.2, 0.1, 0.05] * 4
    labels = [1, 1, 1, 0, 0, 0] * 4
    groups = [f"g{i // 6}" for i in range(24)]
    interval = cluster_bootstrap(scores, labels, groups, auroc, n_resamples=200)
    assert interval.is_defined
    assert interval.low <= interval.point <= interval.high


def test_resampling_groups_gives_a_wider_interval_than_resampling_rows():
    """The reason the cluster bootstrap exists.

    Rows within a compound are not independent. Treating them as independent produces
    an interval far too narrow -- worse than none, because it looks rigorous.
    """
    scores, labels, groups, rows = [], [], [], []
    for g in range(6):
        for r in range(20):
            scores.append(0.9 if (g + r) % 2 else 0.1)
            labels.append(1 if (g + r) % 2 else 0)
            groups.append(f"g{g}")
            rows.append(f"row{len(rows)}")
    by_group = cluster_bootstrap(scores, labels, groups, auroc, n_resamples=400, seed=3)
    by_row = cluster_bootstrap(scores, labels, rows, auroc, n_resamples=400, seed=3)
    assert by_group.width >= by_row.width


def test_bootstrap_with_one_group_reports_no_interval():
    """Not a zero-width interval, which would read as perfect precision."""
    interval = cluster_bootstrap(
        [0.9, 0.1], [1, 0], ["g", "g"], auroc, n_resamples=50
    )
    assert interval.point is not None
    assert not interval.is_defined
    assert "<2 groups" in interval.method


def test_bootstrap_reports_undefined_when_the_metric_rarely_resolves():
    # Single positive group: most resamples contain one class only.
    scores = [0.9] + [0.1] * 9
    labels = [1] + [0] * 9
    groups = [f"g{i}" for i in range(10)]
    interval = cluster_bootstrap(
        scores, labels, groups, auroc, n_resamples=200, seed=11
    )
    if not interval.is_defined:
        assert "too few resamples" in interval.method


def test_bootstrap_validates_input_lengths():
    with pytest.raises(BootstrapError, match="lengths differ"):
        cluster_bootstrap([0.1], [0, 1], ["g"], auroc)
    with pytest.raises(BootstrapError, match="empty"):
        cluster_bootstrap([], [], [], auroc)


# --------------------------------------------------------------------------- #
# Held-out lockfile
# --------------------------------------------------------------------------- #


def test_held_out_set_can_be_opened_once(tmp_path):
    lock = HeldOutLock(tmp_path / "heldout.lock.json", pipeline_commit="abc123")
    record = lock.open_once(["c1", "c2", "c3"], reason="final evaluation")
    assert record.n_members == 3
    assert record.pipeline_commit == "abc123"
    assert lock.is_open


def test_a_second_open_raises_and_names_the_first(tmp_path):
    lock = HeldOutLock(tmp_path / "heldout.lock.json")
    lock.open_once(["c1", "c2"], reason="final evaluation")
    with pytest.raises(HeldOutLockError, match="already opened"):
        lock.open_once(["c3", "c4"], reason="just one more look")


def test_the_error_explains_what_the_single_look_was_spent_on(tmp_path):
    lock = HeldOutLock(tmp_path / "heldout.lock.json")
    lock.open_once(["c1"], reason="GBM final eval")
    with pytest.raises(HeldOutLockError) as caught:
        lock.open_once(["c2"], reason="second")
    assert "GBM final eval" in str(caught.value)


def test_opening_requires_a_reason(tmp_path):
    lock = HeldOutLock(tmp_path / "heldout.lock.json")
    with pytest.raises(HeldOutLockError, match="requires a stated reason"):
        lock.open_once(["c1"], reason="   ")


def test_release_is_recorded_rather_than_erasing_the_history(tmp_path):
    lock = HeldOutLock(tmp_path / "heldout.lock.json")
    lock.open_once(["c1"], reason="first evaluation")
    lock.release(reason="new held-out set drawn for a new client")
    assert not lock.is_open
    lock.open_once(["c2"], reason="second evaluation")
    # The override stays visible in the artefact.
    assert len(lock.history()) == 2
    assert lock.history()[0]["reason"] == "first evaluation"


def test_the_same_set_cannot_be_reopened_even_after_a_release(tmp_path):
    """A release permits a NEW held-out set, not a second look at the old one."""
    lock = HeldOutLock(tmp_path / "heldout.lock.json")
    lock.open_once(["c1", "c2"], reason="first")
    lock.release(reason="deliberate override")
    with pytest.raises(HeldOutLockError, match="already opened"):
        lock.open_once(["c2", "c1"], reason="sneaking back in")


def test_fingerprint_is_order_independent():
    assert fingerprint(["a", "b", "c"]) == fingerprint(["c", "a", "b"])
    assert fingerprint(["a", "b"]) != fingerprint(["a", "b", "c"])


def test_assert_unopened_does_not_consume_the_single_open(tmp_path):
    lock = HeldOutLock(tmp_path / "heldout.lock.json")
    lock.assert_unopened(["c1"])
    lock.assert_unopened(["c1"])
    lock.open_once(["c1"], reason="now actually open it")
    with pytest.raises(HeldOutLockError):
        lock.assert_unopened(["c1"])


def test_lockfile_refuses_to_overwrite_an_unrelated_file(tmp_path):
    path = tmp_path / "notalock.json"
    path.write_text('{"something": "else"}', encoding="utf-8")
    with pytest.raises(HeldOutLockError, match="not a held-out lockfile"):
        HeldOutLock(path).open_once(["c1"], reason="x")


# --------------------------------------------------------------------------- #
# Calibration
# --------------------------------------------------------------------------- #


def test_perfectly_calibrated_predictions_have_near_zero_ece():
    scores, labels = [], []
    for bucket in range(10):
        p = bucket / 10 + 0.05
        for i in range(100):
            scores.append(p)
            labels.append(1 if i < round(p * 100) else 0)
    calibration = reliability_diagram(scores, labels)
    assert calibration.expected_calibration_error < 0.01


def test_overconfident_predictions_are_caught():
    scores = [0.95] * 100
    labels = [1] * 20 + [0] * 80  # actually 20%
    calibration = reliability_diagram(scores, labels)
    assert calibration.expected_calibration_error == pytest.approx(0.75, abs=0.01)


def test_calibration_refuses_a_non_probability_score():
    """POTS is an unbounded count; Tm is degrees Celsius. An ECE on those is nonsense."""
    with pytest.raises(CalibrationError, match="not a probability range"):
        reliability_diagram([14.6, 250.0, 5095.0], [1, 0, 1])


def test_calibration_can_be_forced_when_the_caller_has_transformed_the_score():
    calibration = reliability_diagram(
        [0.1, 0.9], [0, 1], n_bins=2, assume_probability=True
    )
    assert calibration.n == 2


def test_a_score_of_exactly_one_lands_in_the_final_bin():
    calibration = reliability_diagram([1.0, 0.0], [1, 0], n_bins=4)
    assert calibration.bins[-1].count == 1
    assert calibration.bins[0].count == 1


def test_reliability_diagram_renders():
    calibration = reliability_diagram([0.1, 0.9, 0.8, 0.2], [0, 1, 1, 0], n_bins=4)
    rendered = calibration.render()
    assert "ECE" in rendered and "Brier" in rendered


# --------------------------------------------------------------------------- #
# Power
# --------------------------------------------------------------------------- #


def test_power_rises_with_sample_size():
    assert power.power_for_correlation(20, 0.45) < power.power_for_correlation(50, 0.45)


def test_power_rises_with_effect_size():
    assert power.power_for_correlation(30, 0.20) < power.power_for_correlation(30, 0.60)


def test_required_groups_round_trips_with_achieved_power():
    needed = power.required_groups(0.45, power=0.80)
    assert power.power_for_correlation(needed, 0.45) >= 0.80
    assert power.power_for_correlation(needed - 1, 0.45) < 0.80


def test_the_build_prompts_own_figure_is_optimistic():
    """§6.3 says 20-30 held-out compounds suffice for rho~0.45. They do not.

    At 30 compounds the power is about 66%; 80% needs 41. Recorded as a test so the
    correction is not lost -- an underpowered study that happens to reach significance
    *overstates* the effect, so this is the regime most likely to mislead.
    """
    assert power.power_for_correlation(20, 0.45) < 0.50
    assert power.power_for_correlation(30, 0.45) < 0.70
    assert power.required_groups(0.45, power=0.80) > 30


def test_tiny_held_out_sets_are_called_out():
    assessment = power.assess(3)
    assert assessment.verdict == "underpowered"
    assert "noise" in assessment.message


def test_assessment_verdict_bands():
    assert power.assess(60).verdict == "adequate"
    assert power.assess(25).verdict == "marginal"
    assert power.assess(10).verdict == "underpowered"


def test_underpowered_message_is_blunt():
    message = power.assess(10).message
    assert "UNDERPOWERED" in message
    assert "Do not report a point estimate" in message


def test_minimum_detectable_rho_falls_as_n_rises():
    assert power.detectable_rho(20) > power.detectable_rho(60)


# --------------------------------------------------------------------------- #
# The refusal rule -- §6.3's acceptance criterion
# --------------------------------------------------------------------------- #


class TestRefusalRule:
    def _interval(self, defined=True):
        if defined:
            return Interval(0.8, 0.7, 0.9, 0.95, 100, 5, 100)
        return Interval(0.8, None, None, 0.95, 100, 1, 0)

    def test_a_headline_metric_needs_a_confidence_interval(self):
        with pytest.raises(HarnessError, match="no confidence interval"):
            HeadlineMetric(
                name="auroc",
                scorer="demo",
                split_type="project",
                split_label="fold 1",
                interval=self._interval(defined=False),
                n=100,
                n_groups=5,
                group_unit="project",
            )

    def test_a_headline_metric_needs_a_split_type(self):
        with pytest.raises(HarnessError, match="no split type"):
            HeadlineMetric(
                name="auroc",
                scorer="demo",
                split_type="",  # type: ignore[arg-type]
                split_label="fold 1",
                interval=self._interval(),
                n=100,
                n_groups=5,
                group_unit="project",
            )

    def test_an_unknown_split_type_is_refused(self):
        with pytest.raises(HarnessError, match="unknown split type"):
            HeadlineMetric(
                name="auroc",
                scorer="demo",
                split_type="stratified_random",  # type: ignore[arg-type]
                split_label="fold 1",
                interval=self._interval(),
                n=100,
                n_groups=5,
                group_unit="project",
            )

    def test_a_valid_headline_metric_is_accepted_and_renders(self):
        metric = HeadlineMetric(
            name="auroc",
            scorer="demo",
            split_type="project",
            split_label="fold 1",
            interval=self._interval(),
            n=100,
            n_groups=5,
            group_unit="project",
        )
        assert "0.800 [0.700, 0.900]" in metric.render()
        assert metric.to_dict()["ci_low"] == 0.7


# --------------------------------------------------------------------------- #
# End-to-end
# --------------------------------------------------------------------------- #


def test_harness_refuses_to_run_without_the_batch_only_control():
    instances, labels = dataset()
    with pytest.raises(HarnessError, match="batch-only negative control"):
        run_validation([SeedTmRule(), PotsRule()], instances, labels, n_folds=2)


def test_harness_runs_all_three_split_types_end_to_end():
    instances, labels = dataset(n_projects=6, compounds_per_project=3, transcripts=8)
    control = BatchOnlyControl(features=("batch", "platform")).fit(
        instances, labels, strict=False
    )
    report = run_validation(
        [PotsRule(), control], instances, labels, n_folds=3, n_resamples=120
    )
    assert report.headline, "expected at least one headline metric"
    for metric in report.headline:
        assert metric.interval.is_defined
        assert metric.split_type in ("project", "compound", "random_row")
    assert {m.split_type for m in report.headline} == {
        "project", "compound", "random_row"
    }
    assert report.power["verdict"] in ("adequate", "marginal", "underpowered")
    rendered = report.render()
    assert "headline metrics" in rendered and "power" in rendered


def test_every_emitted_metric_carries_a_ci_and_a_split_type():
    """The acceptance criterion, checked on a real run rather than in isolation."""
    instances, labels = dataset(n_projects=5, transcripts=8)
    control = BatchOnlyControl(features=("batch", "platform")).fit(
        instances, labels, strict=False
    )
    report = run_validation(
        [PotsRule(), control], instances, labels, n_folds=2, n_resamples=100
    )
    for payload in report.to_dict()["headline"]:
        assert payload["ci_low"] is not None
        assert payload["ci_high"] is not None
        assert payload["split_type"]


def test_random_row_metrics_are_marked_diagnostic_only():
    instances, labels = dataset(n_projects=5, transcripts=8)
    control = BatchOnlyControl(features=("batch", "platform")).fit(
        instances, labels, strict=False
    )
    report = run_validation(
        [PotsRule(), control],
        instances,
        labels,
        split_types=("compound", "random_row"),
        n_folds=2,
        n_resamples=100,
    )
    random_row = [m for m in report.headline if m.split_type == "random_row"]
    assert random_row
    assert all(m.diagnostic_only for m in random_row)
    assert all("inflated" in note for m in random_row for note in m.notes)


def test_missing_project_ids_are_reported_not_silently_skipped():
    instances, labels = dataset()
    stripped = [
        Instance(
            compound_id=i.compound_id,
            transcript_id=i.transcript_id,
            guide=i.guide,
            site_counts=i.site_counts,
            context=i.context,
        )
        for i in instances
    ]
    control = BatchOnlyControl(features=("batch", "platform")).fit(
        stripped, labels, strict=False
    )
    report = run_validation(
        [PotsRule(), control], stripped, labels, n_folds=2, n_resamples=60
    )
    reasons = [entry["reason"] for entry in report.undefined]
    assert any("project_id" in reason for reason in reasons)


def test_report_is_json_serialisable():
    import json

    from sirna_ot.canonical import canonical_json

    instances, labels = dataset(n_projects=4, transcripts=6)
    control = BatchOnlyControl(features=("batch", "platform")).fit(
        instances, labels, strict=False
    )
    report = run_validation(
        [PotsRule(), control], instances, labels, n_folds=2, n_resamples=60
    )
    text = canonical_json(report.to_dict())
    assert json.loads(text)["power"]["verdict"]
    assert "\r" not in text


# --------------------------------------------------------------------------- #
# Per-fold refitting
# --------------------------------------------------------------------------- #


def test_fitted_scorers_are_refitted_per_fold():
    """A fitted scorer must see only the training side of each fold.

    Scoring a control fitted on everything would fold its own training data into the
    reported number -- the exact failure this harness exists to prevent.
    """
    from sirna_ot.validation.harness import Fittable, _fit_for_split
    from sirna_ot.validation.splits import holdout

    instances, labels = dataset(n_projects=6, transcripts=8)
    control = BatchOnlyControl(features=("batch", "platform")).fit(
        instances, labels, strict=False
    )
    assert isinstance(control, Fittable)

    split = holdout(instances, "project", test_fraction=0.5)
    refitted, _ = _fit_for_split(control, instances, labels, split)
    assert refitted is not control
    assert refitted.describe()["fitted_on_instances"] == len(split.train)
    # The original must be untouched: the same object is reused across folds.
    assert control.describe()["fitted_on_instances"] == len(instances)


def test_fixed_rules_are_not_refitted():
    from sirna_ot.validation.harness import Fittable, _fit_for_split
    from sirna_ot.validation.splits import holdout

    instances, labels = dataset(n_projects=4)
    rule = PotsRule()
    assert not isinstance(rule, Fittable)
    split = holdout(instances, "compound", test_fraction=0.5)
    returned, _ = _fit_for_split(rule, instances, labels, split)
    assert returned is rule


def test_refit_does_not_mutate_the_original():
    instances, labels = dataset(n_projects=4, transcripts=6)
    control = BatchOnlyControl(features=("batch",)).fit(
        instances, labels, strict=False
    )
    before = control.describe()
    control.refit(instances[:10], labels[:10])
    assert control.describe() == before

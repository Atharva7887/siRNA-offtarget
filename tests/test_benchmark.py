"""The labels -> baselines -> harness bridge (`labels/benchmark.py`).

Every fixture here is synthetic and in-memory. The module's job is to refuse the four
silent failures -- a dropped `project_id`, a compound attribute in `context`, an
unstated threshold, and an unenumerated guide scored as clean -- so most of these tests
assert a refusal rather than a value.
"""

from __future__ import annotations

import pytest

from sirna_ot.baselines.base import Instance
from sirna_ot.baselines.batch_only import ControlLeakError, assert_context_only
from sirna_ot.config import load_config
from sirna_ot.enumerate.seed import SEED_SITE_CLASSES
from sirna_ot.labels.assemble import LabelConfig, build_strategy
from sirna_ot.labels.benchmark import (
    BROADCAST_WARNING,
    NO_NEAR_MATCH_WARNING,
    BenchmarkError,
    BenchmarkReport,
    build_benchmark_inputs,
    build_instances,
    experiment_context,
    render_benchmark,
    score_baselines,
    summarise,
)
from sirna_ot.labels.dataset import LabelledDataset
from sirna_ot.labels.records import CompoundRecord, Condition, Dose, Measurement
from sirna_ot.validation.harness import ValidationReport

ALPHABET = "ACGT"
CELL_SYSTEMS = ("HepG2", "Huh7")


# ---------------------------------------------------------------------------
# fixtures
# ---------------------------------------------------------------------------


def guide_for(index: int) -> str:
    """A distinct 21-mer per compound, so the integrity check sees no collisions."""
    head = "".join(ALPHABET[(index // 4**k) % 4] for k in range(3))
    return head + "ACGTACGTACGTACGTAC"


def condition(cell: str) -> Condition:
    return Condition(
        cell_system=cell,
        dose=Dose(10.0, "nM"),
        timepoint="24h",
        platform="rnaseq",
    )


def make_dataset(
    *,
    n_projects: int = 4,
    compounds_per_project: int = 2,
    transcripts: int = 6,
    with_project: bool = True,
    skew: bool = False,
) -> LabelledDataset:
    """`skew` makes alternate compounds promiscuous, so a unit-level label has two
    classes; the default spreads the down-calls evenly and every unit scores alike."""
    records: list[CompoundRecord] = []
    measurements: list[Measurement] = []
    index = 0
    for p in range(n_projects):
        for c in range(compounds_per_project):
            compound_id = f"P{p}-C{c}"
            records.append(
                CompoundRecord(
                    compound_id=compound_id,
                    guide=guide_for(index),
                    passenger=None,
                    project_id=f"PRJ{p}" if with_project else None,
                )
            )
            for cell in CELL_SYSTEMS:
                cond = condition(cell)
                for t in range(transcripts):
                    if skew:
                        down = t < (5 if index % 2 == 0 else 1)
                    else:
                        down = (index + t) % 3 == 0
                    measurements.append(
                        Measurement(
                            compound_id=compound_id,
                            condition=cond,
                            transcript_id=f"T{t}",
                            log2fc=-1.5 if down else 0.1,
                            padj=0.001 if down else 0.6,
                            baseline_expression=10.0 + t,
                        )
                    )
            index += 1
    return LabelledDataset.build(
        records, measurements, source="synthetic", licence="test-only"
    )


def site_counts_for(dataset: LabelledDataset, *, transcripts: int = 6, skip=()):
    """Seed-route output: one entry per (guide, transcript) except `skip`."""
    counts: dict[tuple[str, str], dict[str, int]] = {}
    for position, record in enumerate(sorted(dataset.records, key=lambda r: r.compound_id)):
        for t in range(transcripts):
            pair = (record.guide.upper(), f"T{t}")
            if pair in skip:
                continue
            counts[pair] = {
                "8mer": (position + t) % 2,
                "7mer-m8": t % 3,
                "7mer-A1": (position + 1) % 2,
                "6mer": t,
            }
    return counts


def label_set(dataset: LabelledDataset, strategy: str, **overrides):
    config = LabelConfig(strategy=strategy, **overrides)
    return build_strategy(config).label(dataset)


@pytest.fixture(scope="module")
def config():
    return load_config("public")


# ---------------------------------------------------------------------------
# both label units
# ---------------------------------------------------------------------------


class TestLabelUnits:
    def test_transcript_level_gives_one_instance_per_label(self):
        dataset = make_dataset()
        labels = label_set(dataset, "transcript_level")
        assert labels.unit == "compound_condition_transcript"

        instances, values = build_instances(dataset, labels, site_counts_for(dataset))

        assert len(instances) == len(values) == labels.n
        assert set(values) <= {0, 1}
        # Instance identity reproduces the label key exactly.
        assert {(i.compound_id, i.transcript_id) for i in instances} == {
            (key[0], key[2]) for key in labels.values
        }

    def test_unit_level_label_is_broadcast_over_every_transcript(self):
        dataset = make_dataset(transcripts=6)
        labels = label_set(dataset, "binary", binary_source="de_count", binary_threshold=0.0)
        assert labels.unit == "compound_condition"

        built = build_benchmark_inputs(dataset, labels, site_counts_for(dataset))

        # 8 compounds x 2 conditions = 16 units, 6 transcripts each.
        assert labels.n == 16
        assert len(built.instances) == 16 * 6 == 96
        broadcast = built.provenance["broadcast"]
        assert broadcast["applied"] is True
        assert broadcast["independent_labels"] == 16
        assert broadcast["rows_per_label"] == 6.0
        assert BROADCAST_WARNING in built.provenance["notes"]

        # Every transcript of a unit carries that unit's single label: the honest
        # consequence is that there is no per-transcript truth in these labels at all.
        by_unit: dict[tuple[str, str], set[int]] = {}
        for instance, value in zip(built.instances, built.labels):
            by_unit.setdefault(
                (instance.compound_id, instance.context["cell_system"]), set()
            ).add(value)
        assert all(len(values) == 1 for values in by_unit.values())

    def test_unit_level_broadcast_respects_the_on_target_exclusion(self):
        dataset = make_dataset(transcripts=6)
        # Mark T0 of every measurement as the intended target.
        from dataclasses import replace

        flagged = tuple(
            replace(m, is_on_target=(m.transcript_id == "T0"))
            for m in dataset.measurements
        )
        dataset = replace(dataset, measurements=flagged)

        labels = label_set(dataset, "binary", binary_source="de_count", binary_threshold=0.0)
        built = build_benchmark_inputs(dataset, labels, site_counts_for(dataset))

        assert all(i.transcript_id != "T0" for i in built.instances)
        assert built.provenance["broadcast"]["excluded_on_target_rows"] == 16


# ---------------------------------------------------------------------------
# project_id
# ---------------------------------------------------------------------------


class TestProjectId:
    def test_project_id_propagates_from_the_compound_record(self):
        dataset = make_dataset()
        labels = label_set(dataset, "transcript_level")
        instances, _ = build_instances(dataset, labels, site_counts_for(dataset))

        assert all(i.project_id is not None for i in instances)
        assert {i.project_id for i in instances} == {"PRJ0", "PRJ1", "PRJ2", "PRJ3"}
        for instance in instances:
            assert instance.project_id == f"PRJ{instance.compound_id[1]}"

    def test_a_dataset_without_project_id_is_recorded_not_patched(self):
        dataset = make_dataset(with_project=False)
        labels = label_set(dataset, "transcript_level")
        built = build_benchmark_inputs(dataset, labels, site_counts_for(dataset))

        assert all(i.project_id is None for i in built.instances)
        # Never silently defaulted to compound_id.
        assert all(i.project_id != i.compound_id for i in built.instances)
        assert built.provenance["projects"]["instances_without_project_id"] == len(
            built.instances
        )
        assert any("project_id" in note for note in built.provenance["notes"])

    def test_score_baselines_refuses_a_project_split_without_project_id(self, config):
        dataset = make_dataset(with_project=False)
        labels = label_set(dataset, "transcript_level")
        with pytest.raises(BenchmarkError, match="project-disjoint headline split"):
            score_baselines(
                dataset, labels, site_counts_for(dataset), config, n_folds=2
            )

    def test_the_weaker_split_can_be_asked_for_explicitly(self, config):
        dataset = make_dataset(with_project=False)
        labels = label_set(dataset, "transcript_level")
        report = score_baselines(
            dataset,
            labels,
            site_counts_for(dataset),
            config,
            split_types=("compound",),
            n_folds=2,
            n_resamples=40,
        )
        assert isinstance(report, ValidationReport)


# ---------------------------------------------------------------------------
# context
# ---------------------------------------------------------------------------


class TestContext:
    def test_context_is_experiment_only(self):
        dataset = make_dataset()
        labels = label_set(dataset, "transcript_level")
        instances, _ = build_instances(dataset, labels, site_counts_for(dataset))

        for instance in instances[:20]:
            # The control's own deny-list, applied to what we actually built.
            assert_context_only(sorted(instance.context))

        context = instances[0].context
        assert set(context) == {"cell_system", "dose_band", "timepoint", "platform"}
        assert context["cell_system"] in CELL_SYSTEMS
        assert context["dose_band"] == "10nM"
        # Nothing identifying the compound leaked in under any name.
        assert instances[0].compound_id not in context.values()
        assert instances[0].guide not in context.values()
        assert instances[0].transcript_id not in context.values()

    def test_a_compound_describing_extra_is_refused(self):
        bad = Condition(cell_system="HepG2", extra={"guide_gc": "0.52"})
        with pytest.raises(ControlLeakError, match="guide"):
            experiment_context(bad)

    def test_an_extra_may_not_shadow_a_core_context_field(self):
        bad = Condition(cell_system="HepG2", extra={"cell_system": "Huh7"})
        with pytest.raises(BenchmarkError, match="collides"):
            experiment_context(bad)

    def test_unrecorded_dose_is_not_zero(self):
        context = experiment_context(Condition(cell_system="HepG2"))
        assert context["dose_band"] == "<unrecorded>"
        assert context["dose_band"] not in ("", "0", "0.0")


# ---------------------------------------------------------------------------
# missing enumeration output
# ---------------------------------------------------------------------------


class TestMissingSiteCounts:
    def test_a_missing_pair_for_an_enumerated_guide_is_an_explicit_zero(self):
        dataset = make_dataset()
        labels = label_set(dataset, "transcript_level")
        first = sorted(dataset.records, key=lambda r: r.compound_id)[0]
        skip = {(first.guide.upper(), "T3")}
        counts = site_counts_for(dataset, skip=skip)

        built = build_benchmark_inputs(dataset, labels, counts)

        zeroed = [
            i
            for i in built.instances
            if i.compound_id == first.compound_id and i.transcript_id == "T3"
        ]
        assert zeroed, "the pair should still produce instances"
        for instance in zeroed:
            # Every class present with an explicit zero, never an empty mapping: POTS
            # must be able to tell "no sites" from "class not assessed".
            assert dict(instance.site_counts) == {c: 0 for c in SEED_SITE_CLASSES}
        # Both conditions of the unit.
        assert built.provenance["site_counts"]["pairs_zero_filled"] == len(zeroed) == 2

    def test_the_zero_fill_can_be_refused_explicitly(self):
        dataset = make_dataset()
        labels = label_set(dataset, "transcript_level")
        first = sorted(dataset.records, key=lambda r: r.compound_id)[0]
        counts = site_counts_for(dataset, skip={(first.guide.upper(), "T3")})

        with pytest.raises(BenchmarkError, match="no site_counts entry"):
            build_instances(dataset, labels, counts, on_missing_pair="error")

    def test_skip_drops_the_pair_and_says_how_many(self):
        dataset = make_dataset()
        labels = label_set(dataset, "transcript_level")
        first = sorted(dataset.records, key=lambda r: r.compound_id)[0]
        counts = site_counts_for(dataset, skip={(first.guide.upper(), "T3")})

        built = build_benchmark_inputs(
            dataset, labels, counts, on_missing_pair="skip"
        )
        assert built.provenance["site_counts"]["pairs_skipped"] == 2
        assert len(built.instances) == labels.n - 2

    def test_a_guide_absent_from_site_counts_entirely_is_an_error(self):
        dataset = make_dataset()
        labels = label_set(dataset, "transcript_level")
        first = sorted(dataset.records, key=lambda r: r.compound_id)[0]
        counts = {
            pair: value
            for pair, value in site_counts_for(dataset).items()
            if pair[0] != first.guide.upper()
        }

        with pytest.raises(BenchmarkError, match="never.*enumerated"):
            build_instances(dataset, labels, counts)

    def test_an_unenumerated_guide_can_be_zero_filled_on_request_and_is_flagged(self):
        dataset = make_dataset()
        labels = label_set(dataset, "transcript_level")
        first = sorted(dataset.records, key=lambda r: r.compound_id)[0]
        counts = {
            pair: value
            for pair, value in site_counts_for(dataset).items()
            if pair[0] != first.guide.upper()
        }

        built = build_benchmark_inputs(
            dataset, labels, counts, on_missing_guide="zero"
        )
        assert built.provenance["site_counts"]["guides_missing"] == [
            first.guide.upper()
        ]
        assert any("artefact" in note for note in built.provenance["notes"])

    def test_an_unrecognised_site_class_is_refused(self):
        dataset = make_dataset()
        labels = label_set(dataset, "transcript_level")
        counts = dict(site_counts_for(dataset))
        pair = next(iter(sorted(counts)))
        counts[pair] = {**counts[pair], "5mer": 3}

        with pytest.raises(BenchmarkError, match="unrecognised site class"):
            build_instances(dataset, labels, counts)


# ---------------------------------------------------------------------------
# near-match geometry
# ---------------------------------------------------------------------------


class TestNearMatch:
    def test_absent_geometry_is_recorded_as_collapsing_the_two_sidirect_rules(self):
        dataset = make_dataset()
        labels = label_set(dataset, "transcript_level")
        built = build_benchmark_inputs(dataset, labels, site_counts_for(dataset))

        assert all(i.mismatch_positions is None for i in built.instances)
        assert NO_NEAR_MATCH_WARNING in built.provenance["notes"]
        assert built.provenance["near_match"]["mismatch_positions_supplied"] is False

    def test_an_empty_position_tuple_is_not_collapsed_to_none(self):
        dataset = make_dataset()
        labels = label_set(dataset, "transcript_level")
        first = sorted(dataset.records, key=lambda r: r.compound_id)[0]
        perfect = (first.guide.upper(), "T0")
        mismatched = (first.guide.upper(), "T1")

        instances, _ = build_instances(
            dataset,
            labels,
            site_counts_for(dataset),
            mismatch_positions={perfect: [], mismatched: [3, 11]},
        )
        by_pair = {
            (i.guide.upper(), i.transcript_id): i.mismatch_positions for i in instances
        }
        # () = a site with zero mismatches (most dangerous);
        # None = no site at all (safest). Opposite ends, both falsy.
        assert by_pair[perfect] == ()
        assert by_pair[mismatched] == (3, 11)
        assert by_pair[(first.guide.upper(), "T2")] is None


# ---------------------------------------------------------------------------
# the threshold
# ---------------------------------------------------------------------------


class TestThreshold:
    def test_a_continuous_label_set_requires_a_threshold(self):
        dataset = make_dataset()
        labels = label_set(dataset, "de_count")
        assert labels.unit == "compound_condition"

        with pytest.raises(BenchmarkError, match="threshold is required"):
            build_instances(dataset, labels, site_counts_for(dataset))

    def test_the_threshold_is_recorded_and_changes_the_positive_set(self):
        dataset = make_dataset()
        labels = label_set(dataset, "de_count")
        values = sorted(labels.values.values())
        low, high = values[0] - 1.0, values[-1] + 1.0

        inclusive = build_benchmark_inputs(
            dataset, labels, site_counts_for(dataset), threshold=low
        )
        exclusive = build_benchmark_inputs(
            dataset, labels, site_counts_for(dataset), threshold=high
        )

        assert inclusive.label_threshold == low
        assert inclusive.n_positive == len(inclusive.labels)
        assert exclusive.n_positive == 0

    def test_an_already_binary_label_set_needs_none(self):
        dataset = make_dataset()
        labels = label_set(dataset, "transcript_level")
        built = build_benchmark_inputs(dataset, labels, site_counts_for(dataset))
        assert built.label_threshold is None
        assert 0 < built.n_positive < len(built.labels)

    def test_a_binary_strategy_still_accepts_an_explicit_threshold(self):
        dataset = make_dataset()
        labels = label_set(
            dataset, "binary", binary_source="de_count", binary_threshold=0.0
        )
        built = build_benchmark_inputs(
            dataset, labels, site_counts_for(dataset), threshold=0.5
        )
        assert built.label_threshold == 0.5


# ---------------------------------------------------------------------------
# the run
# ---------------------------------------------------------------------------


@pytest.fixture(scope="module")
def report(config):
    dataset = make_dataset()
    labels = label_set(dataset, "transcript_level")
    return score_baselines(
        dataset,
        labels,
        site_counts_for(dataset),
        config,
        split_types=("project", "compound"),
        n_folds=2,
        n_resamples=40,
    )


class TestScoreBaselines:
    def test_it_is_a_validation_report(self, report):
        assert isinstance(report, ValidationReport)
        assert isinstance(report, BenchmarkReport)

    def test_the_batch_only_control_is_present(self, report):
        assert "batch_only_control" in report.scorers
        assert report.scorers["batch_only_control"]["knows_about_compound"] is False
        # And the two published rules alongside it.
        assert {"sidirect_seed_tm", "sidirect_full", "sispotr_pots"} <= set(
            report.scorers
        )

    def test_every_headline_metric_names_its_split(self, report):
        # Guard the assertion below against passing vacuously on an empty report.
        assert report.headline, "no headline metric survived; the loop below is empty"
        assert {m.scorer for m in report.headline} >= {"batch_only_control"}
        for metric in report.headline:
            assert metric.split_type in ("project", "compound")
            assert metric.interval.is_defined

    def test_the_report_carries_the_label_definition(self, report):
        assert report.label_strategy == "transcript_level"
        assert report.label_unit == "compound_condition_transcript"
        payload = report.to_dict()
        assert payload["labels"]["strategy"] == "transcript_level"

    def test_a_single_class_label_set_is_refused(self, config):
        dataset = make_dataset()
        labels = label_set(dataset, "de_count")
        with pytest.raises(BenchmarkError, match="every label is"):
            score_baselines(
                dataset,
                labels,
                site_counts_for(dataset),
                config,
                threshold=max(labels.values.values()) + 1.0,
                n_folds=2,
                n_resamples=20,
            )


# ---------------------------------------------------------------------------
# rendering
# ---------------------------------------------------------------------------


class TestRender:
    def test_render_names_the_label_strategy(self, config):
        dataset = make_dataset()
        labels = label_set(dataset, "transcript_level")
        report = score_baselines(
            dataset,
            labels,
            site_counts_for(dataset),
            config,
            split_types=("compound",),
            n_folds=2,
            n_resamples=40,
        )
        rendered = report.render()
        assert "label definition" in rendered
        assert "transcript_level" in rendered
        assert "headline metrics" in rendered
        assert rendered == render_benchmark(report)

    def test_a_unit_level_report_renders_the_broadcast_warning(self, config):
        """The consequence of broadcasting reaches the artefact, not just the docstring."""
        dataset = make_dataset(transcripts=9, skew=True)
        labels = label_set(
            dataset,
            "binary",
            binary_source="de_count",
            detection_power_correction=False,
            binary_threshold=3.0,
        )
        report = score_baselines(
            dataset,
            labels,
            site_counts_for(dataset, transcripts=9),
            config,
            split_types=("compound",),
            n_folds=2,
            n_resamples=40,
        )
        rendered = report.render()
        assert "LABEL IS UNIT-LEVEL" in rendered
        assert "9.0 rows per label" in rendered
        assert "average precision" in rendered

    def test_a_bare_validation_report_cannot_be_rendered_without_its_label(self):
        bare = ValidationReport(
            headline=(), undefined=(), power={"message": "n/a"}, splits=(),
            scorers={}, inflation={},
        )
        with pytest.raises(BenchmarkError, match="LabelSet"):
            render_benchmark(bare)
        with pytest.raises(BenchmarkError, match="LabelSet"):
            summarise(bare)

    def test_rendering_under_a_different_label_is_refused(self, config):
        dataset = make_dataset()
        labels = label_set(dataset, "transcript_level")
        report = score_baselines(
            dataset,
            labels,
            site_counts_for(dataset),
            config,
            split_types=("compound",),
            n_folds=2,
            n_resamples=20,
        )
        other = label_set(dataset, "de_count")
        with pytest.raises(BenchmarkError, match="mislabel"):
            render_benchmark(report, other)

    def test_a_report_cannot_be_built_without_naming_its_label(self):
        with pytest.raises(BenchmarkError, match="name the label strategy"):
            BenchmarkReport(
                headline=(), undefined=(), power={}, splits=(), scorers={},
                inflation={},
            )


# ---------------------------------------------------------------------------
# determinism
# ---------------------------------------------------------------------------


def test_instances_and_labels_are_deterministic():
    dataset = make_dataset()
    labels = label_set(dataset, "transcript_level")
    counts = site_counts_for(dataset)

    first = build_instances(dataset, labels, counts)
    second = build_instances(dataset, labels, counts)

    assert first[0] == second[0]
    assert first[1] == second[1]
    keys = [(i.compound_id, i.context["cell_system"], i.transcript_id) for i in first[0]]
    assert keys == sorted(keys)


def test_instances_are_the_level_two_prediction_unit():
    dataset = make_dataset()
    labels = label_set(dataset, "transcript_level")
    instances, _ = build_instances(dataset, labels, site_counts_for(dataset))
    assert all(isinstance(i, Instance) for i in instances)
    assert all(i.group == i.compound_id for i in instances)

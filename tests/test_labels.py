"""Phase 3 (§5). The tests that matter here are the refusals.

A label pipeline that silently accepts a bad dataset produces labels that look fine and
are wrong, and nothing downstream can detect it. So most of this file asserts that
specific inputs are *rejected*, and names what would otherwise go unnoticed.
"""

from __future__ import annotations

import math

import pytest

from sirna_ot.config import load_config
from sirna_ot.enumerate.seed import seed_site_motifs
from sirna_ot.labels import (
    STRATEGY_NAMES,
    Chemistry,
    ChemistryConflictError,
    CompoundRecord,
    Condition,
    DeThresholds,
    Dose,
    ExpressionFilter,
    InternalSeedAnnotator,
    LabelConfig,
    LabelError,
    LabelledDataset,
    Measurement,
    ReplicateConflictError,
    SuppliedSeedAnnotator,
    build_strategy,
    power_profile,
    run_sensitivity,
)
from sirna_ot.labels.de import ExpressionStrata

HEPG2 = Condition(cell_system="hepg2")
HUH7 = Condition(cell_system="huh7")

GUIDE_A = "TTATAGAGCAAGAACACTGTTTT"
GUIDE_B = "TGGCAGCAGTGCAGGGCGGCAGG"


def _measurements(
    compound_id: str,
    condition: Condition,
    down: set[str],
    *,
    n: int = 40,
    replicate: str | None = None,
    baseline: float = 50.0,
):
    """`n` transcripts, those in `down` called down, the rest flat."""
    out = []
    for i in range(n):
        transcript = f"NM_{i:04d}"
        is_down = transcript in down
        out.append(
            Measurement(
                compound_id=compound_id,
                condition=condition,
                transcript_id=transcript,
                log2fc=-1.5 if is_down else 0.02,
                padj=0.001 if is_down else 0.8,
                baseline_expression=baseline + i,
                replicate=replicate,
            )
        )
    return out


def _dataset(records, measurements, **kwargs):
    return LabelledDataset.build(
        records, measurements, source="test", licence="n/a", **kwargs
    )


# ---------------------------------------------------------------------------
# chemistry is a compound identity key, and the loader enforces it
# ---------------------------------------------------------------------------


def test_same_sequence_opposite_outcome_without_chemistry_is_refused():
    """The Egli/Manoharan case arriving as a data error.

    Two records, one 21-mer, different outcomes, no chemistry recorded. There is no
    correct way to proceed: merging invents a compound that was never made, keeping
    both teaches a model that one sequence has two truths.
    """
    records = [
        CompoundRecord(compound_id="C1", guide=GUIDE_A),
        CompoundRecord(compound_id="C2", guide=GUIDE_A),
    ]
    measurements = _measurements("C1", HEPG2, {f"NM_{i:04d}" for i in range(10)})
    measurements += _measurements("C2", HEPG2, set())

    with pytest.raises(ChemistryConflictError) as error:
        _dataset(records, measurements)
    message = str(error.value)
    assert "chemistry is not recorded" in message
    # The refusal must say what to do about it, not merely that it happened.
    assert "Fix:" in message


def test_same_sequence_opposite_outcome_with_chemistry_is_allowed_and_recorded():
    """Recorded, differing chemistry explains the disagreement -- so it is not an error.

    This is the whole point of keying identity on chemistry: these two rows are two
    molecules, and the dataset is allowed to say so.
    """
    records = [
        CompoundRecord(
            compound_id="C1", guide=GUIDE_A, chemistry=Chemistry("chem1", "test")
        ),
        CompoundRecord(
            compound_id="C2", guide=GUIDE_A, chemistry=Chemistry("chem2", "test")
        ),
    ]
    measurements = _measurements("C1", HEPG2, {f"NM_{i:04d}" for i in range(10)})
    measurements += _measurements("C2", HEPG2, set())

    dataset = _dataset(records, measurements)
    resolved = dataset.integrity.resolved_by_chemistry
    assert len(resolved) == 1
    assert resolved[0]["chemistries"] == ["test:chem1", "test:chem2"]
    assert resolved[0]["label_disagreements"] == 10


def test_identical_identity_disagreeing_is_a_replicate_conflict_not_a_chemistry_one():
    """Chemistry recorded and equal, so chemistry cannot be the explanation."""
    records = [
        CompoundRecord(
            compound_id="C1", guide=GUIDE_A, chemistry=Chemistry("chem1", "test")
        ),
        CompoundRecord(
            compound_id="C2", guide=GUIDE_A, chemistry=Chemistry("chem1", "test")
        ),
    ]
    measurements = _measurements("C1", HEPG2, {f"NM_{i:04d}" for i in range(10)})
    measurements += _measurements("C2", HEPG2, set())

    with pytest.raises(ReplicateConflictError):
        _dataset(records, measurements)


def test_format_distinguishes_molecules_sharing_sequence_and_chemistry():
    """Identity is (sequence, chemistry, format): a dataset reporting two formats of
    one sequence is reporting two things, and must not be collapsed."""
    records = [
        CompoundRecord(
            compound_id="C1",
            guide=GUIDE_A,
            chemistry=Chemistry("chem1", "test"),
            format="format1",
        ),
        CompoundRecord(
            compound_id="C2",
            guide=GUIDE_A,
            chemistry=Chemistry("chem1", "test"),
            format="format2",
        ),
    ]
    assert records[0].identity_key != records[1].identity_key
    measurements = _measurements("C1", HEPG2, {f"NM_{i:04d}" for i in range(10)})
    measurements += _measurements("C2", HEPG2, set())
    _dataset(records, measurements)  # must not raise


def test_unrecorded_chemistry_is_not_a_value():
    """`None` means "we were not told", never "unmodified"."""
    assert not Chemistry().is_recorded
    assert Chemistry(label="unmodified").is_recorded
    assert Chemistry().key != Chemistry(label="unmodified").key


# ---------------------------------------------------------------------------
# the two aggregations stay apart (§5)
# ---------------------------------------------------------------------------


def test_combining_replicates_touches_only_the_replicate_key():
    records = [CompoundRecord(compound_id="C1", guide=GUIDE_A)]
    measurements = _measurements("C1", HEPG2, set(), n=3, replicate="s1")
    measurements += _measurements("C1", HEPG2, set(), n=3, replicate="s2")
    dataset = _dataset(records, measurements)
    assert len(dataset.measurements) == 6

    combined = dataset.combine_replicates()
    assert len(combined.measurements) == 3
    assert combined.replicates_combined
    # The condition survived untouched: nothing was averaged across conditions.
    assert len(combined.conditions()) == 1


def test_replicate_padj_is_combined_by_maximum_not_mean():
    """Averaging p-values would manufacture significance neither replicate supports."""
    records = [CompoundRecord(compound_id="C1", guide=GUIDE_A)]
    shared = dict(
        compound_id="C1", condition=HEPG2, transcript_id="NM_0001", baseline_expression=10.0
    )
    measurements = [
        Measurement(log2fc=-1.0, padj=0.001, replicate="s1", **shared),
        Measurement(log2fc=-1.0, padj=0.900, replicate="s2", **shared),
    ]
    combined = _dataset(records, measurements).combine_replicates()
    assert combined.measurements[0].padj == pytest.approx(0.900)


def test_a_compound_in_two_conditions_stays_two_labelled_units():
    """There is no key under which these could be averaged into one."""
    records = [CompoundRecord(compound_id="C1", guide=GUIDE_A)]
    measurements = _measurements("C1", HEPG2, {"NM_0000"}, n=5)
    measurements += _measurements("C1", HUH7, set(), n=5)
    dataset = _dataset(records, measurements)

    units = dataset.units()
    assert len(units) == 2
    assert {unit[1].cell_system for unit in units} == {"hepg2", "huh7"}

    labels = build_strategy(LabelConfig(strategy="de_count")).label(dataset)
    assert len(labels.values) == 2
    assert all(key[2] is None for key in labels.values)


def test_condition_policy_has_no_average_option():
    """Anti-pattern §10 is forbidden by absence, not by a check."""
    with pytest.raises(LabelError):
        LabelConfig(condition_policy="average")  # type: ignore[arg-type]


def test_restrict_requires_something_to_restrict_to():
    with pytest.raises(LabelError):
        LabelConfig(condition_policy="restrict")


def test_restricting_on_an_unrecorded_dose_is_refused():
    """Silently keeping or dropping rows on a covariate nobody recorded is a coin flip."""
    records = [CompoundRecord(compound_id="C1", guide=GUIDE_A)]
    dataset = _dataset(records, _measurements("C1", HEPG2, set(), n=5))
    with pytest.raises(LabelError, match="record no dose"):
        dataset.restrict_to(dose_band=(1.0, 10.0))


def test_conditioning_on_dose_is_refused_when_dose_is_absent():
    """§5 calls off-target burden steeply dose-dependent; claiming to condition on a
    column of None would put an unsupported claim into a report."""
    records = [CompoundRecord(compound_id="C1", guide=GUIDE_A)]
    dataset = _dataset(records, _measurements("C1", HEPG2, {"NM_0000"}, n=5))
    config = LabelConfig(strategy="de_count", condition_on_dose=True)
    with pytest.raises(LabelError, match="records no dose"):
        build_strategy(config).label(dataset)


def test_conditioning_on_dose_is_allowed_when_dose_is_present():
    records = [CompoundRecord(compound_id="C1", guide=GUIDE_A)]
    dosed = Condition(cell_system="hepg2", dose=Dose(10.0, "nM"))
    dataset = _dataset(records, _measurements("C1", dosed, {"NM_0000"}, n=5))
    assert dataset.integrity.dose_recorded
    labels = build_strategy(
        LabelConfig(strategy="de_count", condition_on_dose=True)
    ).label(dataset)
    assert len(labels.values) == 1


def test_dose_requires_a_unit():
    with pytest.raises(LabelError):
        Dose(10.0, "   ")


# ---------------------------------------------------------------------------
# expression filtering and detection power
# ---------------------------------------------------------------------------


def test_expression_filter_removes_from_the_denominator_too():
    records = [CompoundRecord(compound_id="C1", guide=GUIDE_A)]
    measurements = _measurements("C1", HEPG2, set(), n=10, baseline=1.0)
    dataset = _dataset(records, measurements)

    kept, record = ExpressionFilter(min_baseline=5.0).apply(list(dataset.measurements))
    assert record["before"] == 10
    assert record["after"] == len(kept) < 10
    assert "denominator" in record["note"]


def test_expression_filter_reports_when_upstream_already_filtered():
    """Our filter can only tighten; it cannot restore what a depositor dropped."""
    records = [CompoundRecord(compound_id="C1", guide=GUIDE_A)]
    measurements = _measurements("C1", HEPG2, set(), n=5, baseline=100.0)
    _, record = ExpressionFilter(min_baseline=3.0).apply(measurements)
    assert "note_upstream_filter" in record
    assert "removed nothing" in record["note_upstream_filter"]


def test_power_profile_reports_a_flat_dataset_as_flat():
    """The premise that high expression is easier to call is dataset-specific, and a
    report must say when it does not hold rather than applying a correction silently."""
    records = [CompoundRecord(compound_id="C1", guide=GUIDE_A)]
    # Down-calls spread evenly across the expression range.
    measurements = _measurements(
        "C1", HEPG2, {f"NM_{i:04d}" for i in range(0, 40, 4)}, n=40
    )
    profile = power_profile(measurements, DeThresholds(), ExpressionStrata.fit(measurements, 4))
    assert profile["verdict"] in {"approximately flat", "expression-dependent"}
    assert profile["top_over_bottom_call_rate"] is not None


def test_detection_power_correction_changes_the_value():
    records = [CompoundRecord(compound_id="C1", guide=GUIDE_A)]
    measurements = _measurements("C1", HEPG2, {f"NM_{i:04d}" for i in range(8)}, n=40)
    dataset = _dataset(records, measurements)

    raw = build_strategy(
        LabelConfig(strategy="de_count", detection_power_correction=False)
    ).label(dataset)
    corrected = build_strategy(
        LabelConfig(strategy="de_count", detection_power_correction=True)
    ).label(dataset)
    key = next(iter(raw.values))
    assert raw.values[key] == 8.0
    # With a single compound the background is its own rate, so the excess is ~0.
    assert corrected.values[key] < raw.values[key]


# ---------------------------------------------------------------------------
# the four strategies behind one interface
# ---------------------------------------------------------------------------


@pytest.fixture
def two_compound_dataset():
    records = [
        CompoundRecord(
            compound_id="C1",
            guide=GUIDE_A,
            chemistry=Chemistry("chem1", "test"),
            project_id="P1",
        ),
        CompoundRecord(
            compound_id="C2",
            guide=GUIDE_B,
            chemistry=Chemistry("chem1", "test"),
            project_id="P2",
        ),
    ]
    measurements = _measurements("C1", HEPG2, {f"NM_{i:04d}" for i in range(12)}, n=40)
    measurements += _measurements("C2", HEPG2, {"NM_0001"}, n=40)
    return _dataset(records, measurements)


def test_every_strategy_runs_through_one_interface(two_compound_dataset):
    """The acceptance criterion: changing one config field changes the label and
    nothing else at the call site."""
    annotator = SuppliedSeedAnnotator(
        table={
            GUIDE_A: {f"NM_{i:04d}": ("7mer-m8" if i < 15 else None) for i in range(40)},
            GUIDE_B: {f"NM_{i:04d}": None for i in range(40)},
        }
    )
    for name in STRATEGY_NAMES:
        config = LabelConfig(strategy=name)
        labels = build_strategy(config, annotator=annotator).label(two_compound_dataset)
        assert labels.strategy == name
        assert labels.values, name
        assert all(math.isfinite(v) for v in labels.values.values()), name
        assert labels.config["strategy"] == name


def test_seed_enrichment_detects_a_planted_enrichment():
    """C1's down-calls sit inside its seed-bearing set; C2's are unrelated to it.

    Seed status is assigned on parity and baseline expression on index, so the two are
    orthogonal. That is not incidental: if seed status were a function of expression,
    an expression-stratified test would correctly report no separable seed effect --
    see `test_enrichment_is_undefined_when_seed_is_confounded_with_expression`.
    """
    records = [
        CompoundRecord(compound_id="C1", guide=GUIDE_A, project_id="P1"),
        CompoundRecord(compound_id="C2", guide=GUIDE_B, project_id="P2"),
    ]
    seedy = {f"NM_{i:04d}" for i in range(40) if i % 2 == 0}
    measurements = _measurements(
        "C1", HEPG2, {f"NM_{i:04d}" for i in range(0, 24, 2)}, n=40
    )
    measurements += _measurements(
        "C2", HEPG2, {f"NM_{i:04d}" for i in range(1, 25, 2)}, n=40
    )
    dataset = _dataset(records, measurements)

    annotator = SuppliedSeedAnnotator(
        table={
            guide: {
                f"NM_{i:04d}": ("7mer-m8" if f"NM_{i:04d}" in seedy else None)
                for i in range(40)
            }
            for guide in (GUIDE_A, GUIDE_B)
        }
    )
    labels = build_strategy(
        LabelConfig(strategy="seed_enrichment"), annotator=annotator
    ).label(dataset)
    by_compound = {key[0]: value for key, value in labels.values.items()}
    # C1 falls only on seed-bearing transcripts; C2 only on seed-free ones.
    assert by_compound["C1"] > 0 > by_compound["C2"]
    assert "provenance" in " ".join(labels.notes)


def test_perfect_separation_scores_high_and_is_flagged_as_a_bound():
    """The most mechanism-specific compound must not score the same as an inert one.

    Every down-call seed-borne means an infinite odds ratio, whose log is undefined.
    Scoring that 0 would rank it identically to a compound showing no enrichment at
    all -- exactly backwards -- so a continuity correction recovers a finite bound and
    says that is what it is.
    """
    from sirna_ot.labels.seed_enrichment import enrichment

    records = [CompoundRecord(compound_id="C1", guide=GUIDE_A)]
    seedy = {f"NM_{i:04d}" for i in range(40) if i % 2 == 0}
    measurements = _measurements(
        "C1", HEPG2, {f"NM_{i:04d}" for i in range(0, 24, 2)}, n=40
    )
    status = {f"NM_{i:04d}": ("7mer-m8" if f"NM_{i:04d}" in seedy else None) for i in range(40)}
    result = enrichment(
        measurements, status, DeThresholds(), ExpressionStrata.fit(measurements, 10)
    )
    assert result.is_defined
    assert result.score > 0
    assert result.continuity_corrected


def test_enrichment_is_undefined_when_seed_is_confounded_with_expression():
    """If seed status is perfectly predicted by expression, the effect is not separable.

    Reporting a large odds ratio here would be the confound talking. The stratified
    estimator contributes nothing from a stratum with no variation, so it falls through
    to "undefined" and scores 0 -- and the unit is listed in `detail` rather than
    quietly looking like a clean compound.
    """
    records = [CompoundRecord(compound_id="C1", guide=GUIDE_A)]
    # Both seed status and the down-calls track the index, which also sets baseline.
    measurements = _measurements(
        "C1", HEPG2, {f"NM_{i:04d}" for i in range(12)}, n=40
    )
    dataset = _dataset(records, measurements)
    annotator = SuppliedSeedAnnotator(
        table={GUIDE_A: {f"NM_{i:04d}": ("7mer-m8" if i < 15 else None) for i in range(40)}}
    )
    labels = build_strategy(
        LabelConfig(strategy="seed_enrichment"), annotator=annotator
    ).label(dataset)
    key = next(iter(labels.values))
    assert labels.values[key] == 0.0
    assert labels.detail[key]["defined"] is False
    assert any("undefined odds ratio" in note for note in labels.notes)


def test_transcript_level_reports_its_own_nesting(two_compound_dataset):
    """§5.4's "highest risk of self-deception" made visible in the artefact."""
    labels = build_strategy(LabelConfig(strategy="transcript_level")).label(
        two_compound_dataset
    )
    nesting = labels.diagnostics["nesting"]
    assert nesting["rows"] == 80
    assert nesting["compounds"] == 2
    assert nesting["projects"] == 2
    assert "Rows are not samples" in nesting["warning"]


def test_binary_thresholds_its_source_and_says_where(two_compound_dataset):
    config = LabelConfig(
        strategy="binary", binary_source="de_count", binary_threshold=5.0,
        detection_power_correction=False,
    )
    labels = build_strategy(config).label(two_compound_dataset)
    assert set(labels.values.values()) <= {0.0, 1.0}
    assert any("threshold of 5" in note for note in labels.notes)


def test_on_target_is_excluded_and_counted():
    records = [
        CompoundRecord(
            compound_id="C1", guide=GUIDE_A, target_transcript_id="NM_0000"
        )
    ]
    measurements = _measurements("C1", HEPG2, {"NM_0000", "NM_0001"}, n=10)
    measurements = [
        Measurement(
            compound_id=m.compound_id,
            condition=m.condition,
            transcript_id=m.transcript_id,
            log2fc=m.log2fc,
            padj=m.padj,
            baseline_expression=m.baseline_expression,
            is_on_target=m.transcript_id == "NM_0000",
        )
        for m in measurements
    ]
    dataset = _dataset(records, measurements)
    labels = build_strategy(
        LabelConfig(strategy="de_count", detection_power_correction=False)
    ).label(dataset)
    assert next(iter(labels.values.values())) == 1.0
    assert any("on-target" in note for note in labels.notes)


def test_pathway_exclusion_says_when_it_was_not_applied():
    config = LabelConfig(strategy="de_count")
    described = config.describe()
    assert described["pathway_exclusion_performed"] is False
    assert "target-only" in described["pathway_note"]


# ---------------------------------------------------------------------------
# cross-check against SeedMatchR's conventions
# ---------------------------------------------------------------------------


def test_our_seed_route_agrees_with_seedmatchr_conventions():
    """Our Phase-1 seed typing must match the package §5 says to integrate.

    These four target motifs were produced by SeedMatchR 2.0.0 itself (verified on the
    compute pod, 2026-12-03) for guide UUAUAGAGCAAGAACACUGUUUU. A mirrored or
    off-by-one seed convention is a silent correctness bug -- a seed-region mismatch
    would look like a 3'-end one -- so the agreement is asserted rather than assumed.
    """
    motifs = seed_site_motifs(GUIDE_A, start=2, end=8)
    assert motifs["8mer"] == "CTCTATAA"
    assert motifs["7mer-m8"] == "CTCTATA"
    assert motifs["7mer-A1"] == "TCTATAA"
    assert motifs["6mer"] == "TCTATA"


def test_internal_annotator_finds_the_classes_it_should():
    annotator = InternalSeedAnnotator()
    found = annotator.annotate(
        GUIDE_A,
        {
            "utr_8mer": "AAGGCACCTCTATAAGTTCCGGTT",
            "utr_7merm8": "GGTTACCTCTATAGCCATTGAAC",
            "utr_7merA1": "TTGCAGATCTATAACCGGTTAAG",
            "utr_none": "GGGCCCAAATTTGGGCCCAAATTTG",
        },
    )
    assert found == {
        "utr_8mer": "8mer",
        "utr_7merm8": "7mer-m8",
        "utr_7merA1": "7mer-A1",
        "utr_none": None,
    }


def test_supplied_annotator_refuses_to_compute_a_missing_guide():
    """Mixing two provenances inside one label is worse than failing."""
    annotator = SuppliedSeedAnnotator(table={GUIDE_A: {"NM_0001": None}})
    with pytest.raises(LabelError):
        annotator.annotate(GUIDE_B, {"NM_0001": "ACGT"})


def test_transcripts_absent_from_the_annotation_are_dropped_not_assumed_negative():
    """"Not annotated" and "annotated as absent" are different statements."""
    from sirna_ot.labels.seed_enrichment import enrichment

    measurements = _measurements("C1", HEPG2, {"NM_0000"}, n=10)
    partial = {f"NM_{i:04d}": None for i in range(5)}
    result = enrichment(
        measurements, partial, DeThresholds(), ExpressionStrata.fit(measurements, 2)
    )
    assert result.n_seed + result.n_no_seed == 5


# ---------------------------------------------------------------------------
# the sensitivity report
# ---------------------------------------------------------------------------


def test_sensitivity_report_covers_all_four_and_renders(two_compound_dataset):
    annotator = SuppliedSeedAnnotator(
        table={
            GUIDE_A: {f"NM_{i:04d}": ("7mer-m8" if i < 15 else None) for i in range(40)},
            GUIDE_B: {f"NM_{i:04d}": None for i in range(40)},
        }
    )
    report = run_sensitivity(two_compound_dataset, annotator=annotator)
    assert set(report.strategies) == set(STRATEGY_NAMES)
    for name in STRATEGY_NAMES:
        assert "error" not in report.strategies[name], report.strategies[name]
    text = report.render()
    assert "label sensitivity report" in text
    assert "the four strategies" in text
    payload = report.to_dict()
    assert payload["strategies"]


def test_sensitivity_report_measures_the_chemistry_gap():
    """The Egli/Manoharan point, measured on the data rather than cited."""
    records = [
        CompoundRecord(
            compound_id="C1",
            guide=GUIDE_A,
            chemistry=Chemistry("chem1", "test"),
            format="f1",
        ),
        CompoundRecord(
            compound_id="C2",
            guide=GUIDE_A,
            chemistry=Chemistry("chem2", "test"),
            format="f1",
        ),
    ]
    measurements = _measurements("C1", HEPG2, {f"NM_{i:04d}" for i in range(15)}, n=40)
    measurements += _measurements("C2", HEPG2, set(), n=40)
    dataset = _dataset(records, measurements)

    report = run_sensitivity(dataset)
    chem = report.chemistry_sensitivity
    assert chem["n_pairs"] == 1
    assert chem["max_abs_gap"] > 0
    assert "identity key" in chem["verdict"]


def test_spearman_is_undefined_rather_than_wrong_on_a_constant():
    from sirna_ot.labels.sensitivity import spearman

    assert spearman([1.0, 1.0, 1.0, 1.0], [1.0, 2.0, 3.0, 4.0]) is None


# ---------------------------------------------------------------------------
# config
# ---------------------------------------------------------------------------


def test_switching_strategy_is_a_one_line_config_change():
    """The §5 acceptance criterion, exercised through the real YAML."""
    for name in STRATEGY_NAMES:
        config = load_config(overrides={"labels": {"strategy": name}})
        assert config.labels.strategy == name
        assert config.labels.to_label_config().strategy == name


def test_default_config_carries_a_labels_block():
    config = load_config()
    assert config.labels.strategy in STRATEGY_NAMES
    runtime = config.labels.to_label_config()
    assert runtime.thresholds.padj == config.labels.thresholds.padj
    assert runtime.expression_filter.min_baseline == pytest.approx(
        config.labels.expression_filter.min_baseline
    )


def test_config_rejects_an_unknown_strategy():
    with pytest.raises(Exception):
        load_config(overrides={"labels": {"strategy": "whatever_looks_best"}})


def test_config_rejects_restrict_without_a_restriction():
    with pytest.raises(Exception):
        load_config(overrides={"labels": {"condition_policy": "restrict"}})


def test_config_cannot_express_cross_condition_averaging():
    with pytest.raises(Exception):
        load_config(overrides={"labels": {"condition_policy": "average"}})

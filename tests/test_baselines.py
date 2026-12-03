"""The three Phase-2 baselines (§4) and the contract they share."""

from __future__ import annotations

import pytest

from sirna_ot.baselines.base import (
    BaselineError,
    Instance,
    evaluate_all,
    evaluate_scorer,
    score_instances,
)
from sirna_ot.baselines.batch_only import (
    BatchOnlyControl,
    ControlLeakError,
    assert_context_only,
    audit_context_leakage,
    interpret,
)
from sirna_ot.baselines.sidirect import (
    PUBLISHED_TM_THRESHOLD_C,
    SeedTmRule,
    SiDirectConfig,
    SiDirectRule,
    mismatches_in_window,
    seed_melting_temperature,
)
from sirna_ot.baselines.sispotr import (
    PotsError,
    PotsRule,
    PotsWeights,
    compound_pots,
    pots_percentile,
    pots_score,
)

TAIL = "GCATCTGACTGTA"
CLEAN = "A" + "TACGCGC" + TAIL
PROMISCUOUS = "A" + "TTTTTTT" + TAIL


def make_instance(
    compound="c1",
    transcript="t1",
    guide=CLEAN,
    site_counts=None,
    mismatch_positions=None,
    context=None,
):
    return Instance(
        compound_id=compound,
        transcript_id=transcript,
        guide=guide,
        site_counts=site_counts or {},
        mismatch_positions=mismatch_positions,
        context=context or {},
    )


# --------------------------------------------------------------------------- #
# siDirect
# --------------------------------------------------------------------------- #


def test_seed_tm_uses_only_positions_two_to_eight():
    # Changing the 3' tail must not move the seed Tm at all.
    a = seed_melting_temperature("A" + "TACGCGC" + "GGGGGGGGGGGGG")
    b = seed_melting_temperature("A" + "TACGCGC" + "AAAAAAAAAAAAA")
    assert a == pytest.approx(b)
    # Changing the seed must move it.
    c = seed_melting_temperature("A" + "GGCGCGC" + TAIL)
    assert c != pytest.approx(a)


def test_an_at_rich_seed_melts_below_a_gc_rich_one():
    assert seed_melting_temperature(PROMISCUOUS) < seed_melting_temperature(CLEAN)


def test_guide_too_short_for_its_seed_is_rejected():
    with pytest.raises(ValueError, match="too short"):
        seed_melting_temperature("ACGTA")


def test_seed_tm_rule_is_constant_within_a_compound():
    """A real property of the rule: it cannot rank transcripts, only compounds."""
    instances = [make_instance(transcript=f"t{i}") for i in range(5)]
    scores = SeedTmRule().score(instances)
    assert len(set(scores)) == 1


def test_seed_tm_rule_separates_compounds():
    instances = [
        make_instance(compound="clean", guide=CLEAN),
        make_instance(compound="promiscuous", guide=PROMISCUOUS),
    ]
    clean_score, promiscuous_score = SeedTmRule().score(instances)
    # Higher score = higher risk; the AT-rich seed has the lower Tm, hence lower risk.
    assert promiscuous_score < clean_score


def test_published_threshold_carries_its_caveat():
    rule = SeedTmRule()
    assert rule.config.tm_threshold_c == PUBLISHED_TM_THRESHOLD_C
    assert rule.caveats, "the Freier-vs-Xia mismatch must be stated"
    assert "re-derived" in rule.caveats[0]


def test_a_rederived_threshold_drops_the_caveat():
    rule = SeedTmRule(
        config=SiDirectConfig(tm_threshold_c=18.0, tm_threshold_provenance="rederived")
    )
    assert rule.caveats == ()


def test_describe_records_every_parameter_that_moves_the_score():
    described = SeedTmRule().describe()
    for key in (
        "seed_positions",
        "strand_concentration_m",
        "tm_threshold_c",
        "tm_threshold_provenance",
        "parameter_set",
    ):
        assert key in described


# --- the None-vs-empty distinction ----------------------------------------- #


def test_no_near_match_site_is_not_zero_mismatches():
    assert mismatches_in_window(None) is None
    assert mismatches_in_window(()) == 0


def test_window_is_inclusive_and_in_guide_coordinates():
    assert mismatches_in_window((1, 2, 20, 21), start=2, end=20) == 2


def test_a_transcript_with_no_site_scores_safer_than_a_perfect_match():
    """The inversion this guards against would rank the safest transcripts riskiest.

    `None` (no site found) and `()` (a site with zero mismatches) are both falsy. Any
    code that tests them with a plain truthiness check collapses the two, and the
    safest possible transcript then gets the maximum specificity penalty.
    """
    rule = SiDirectRule()
    no_site, perfect = rule.score(
        [
            make_instance(transcript="none", mismatch_positions=None),
            make_instance(transcript="perfect", mismatch_positions=()),
        ]
    )
    assert no_site < perfect
    # And the gap is the full specificity penalty, not a rounding difference.
    assert perfect - no_site == pytest.approx(rule.specificity_weight * 2)


def test_specificity_term_dominates_the_tm_term():
    rule = SiDirectRule()
    # A low-Tm (safe-seed) compound that pairs perfectly must still outrank a
    # high-Tm compound that is adequately mismatched.
    perfect_safe_seed, mismatched_risky_seed = rule.score(
        [
            make_instance(compound="a", guide=PROMISCUOUS, mismatch_positions=()),
            make_instance(compound="b", guide=CLEAN, mismatch_positions=(3, 9, 15)),
        ]
    )
    assert perfect_safe_seed > mismatched_risky_seed


def test_adequately_mismatched_sites_incur_no_penalty():
    rule = SiDirectRule()
    two, three = rule.score(
        [
            make_instance(transcript="t2", mismatch_positions=(5, 11)),
            make_instance(transcript="t3", mismatch_positions=(5, 11, 17)),
        ]
    )
    assert two == pytest.approx(three)


def test_classify_flags_either_criterion():
    rule = SiDirectRule(
        config=SiDirectConfig(tm_threshold_c=-999.0, tm_threshold_provenance="rederived")
    )
    # Threshold impossibly low, so everything fails criterion 1.
    assert all(rule.classify([make_instance(mismatch_positions=(2, 5, 9))]))

    permissive = SiDirectRule(
        config=SiDirectConfig(tm_threshold_c=999.0, tm_threshold_provenance="rederived")
    )
    # Criterion 1 cannot fire; only the mismatch criterion can.
    assert permissive.classify([make_instance(mismatch_positions=())]) == [True]
    assert permissive.classify([make_instance(mismatch_positions=(2, 5, 9))]) == [False]
    assert permissive.classify([make_instance(mismatch_positions=None)]) == [False]


# --------------------------------------------------------------------------- #
# siSPOTR POTS
# --------------------------------------------------------------------------- #


def test_pots_is_the_published_weighted_sum():
    counts = {"8mer": 2, "7mer-m8": 3, "7mer-A1": 1, "6mer": 10}
    expected = 2 * 14.6 + 3 * 7.7 + 1 * 6.6 + 10 * 3.6
    assert pots_score(counts) == pytest.approx(expected)


def test_missing_classes_count_as_zero():
    assert pots_score({"8mer": 1}) == pytest.approx(14.6)
    assert pots_score({}) == pytest.approx(0.0)


def test_unknown_site_classes_are_rejected_not_ignored():
    with pytest.raises(PotsError, match="unknown site class"):
        pots_score({"9mer": 1})


def test_weights_must_cover_every_site_class():
    with pytest.raises(PotsError, match="no weight for"):
        PotsWeights(weights={"8mer": 1.0})


def test_weights_reject_unknown_classes_and_negatives():
    with pytest.raises(PotsError, match="unknown site class"):
        PotsWeights(weights={**{c: 1.0 for c in ("8mer", "7mer-m8", "7mer-A1", "6mer")}, "9mer": 1.0})
    with pytest.raises(PotsError, match="non-negative"):
        PotsWeights(weights={"8mer": -1.0, "7mer-m8": 1.0, "7mer-A1": 1.0, "6mer": 1.0})


def test_refitting_requires_provenance():
    weights = PotsWeights()
    new = {"8mer": 20.0, "7mer-m8": 5.0, "7mer-A1": 5.0, "6mer": 1.0}
    with pytest.raises(PotsError, match="provenance"):
        weights.refit(new, "   ")
    refitted = weights.refit(new, "fitted on client set 2026-12")
    assert refitted.weights["8mer"] == 20.0
    assert "client set" in refitted.provenance
    # The published weights must be untouched -- PotsWeights is immutable.
    assert weights.weights["8mer"] == pytest.approx(14.6)


def test_refitted_weights_change_the_score_and_are_declared():
    counts = {"8mer": 1, "7mer-m8": 0, "7mer-A1": 0, "6mer": 0}
    refitted = PotsWeights().refit(
        {"8mer": 30.0, "7mer-m8": 1.0, "7mer-A1": 1.0, "6mer": 1.0}, "refit"
    )
    assert pots_score(counts, refitted) == pytest.approx(30.0)
    assert PotsRule(weights=refitted).describe()["weights_provenance"] == "refit"


def test_compound_pots_equals_scoring_the_summed_counts():
    """The compound-level and transcript-level scopes must agree by construction."""
    per_transcript = [
        {"8mer": 1, "6mer": 4},
        {"7mer-m8": 2, "6mer": 1},
        {"7mer-A1": 3},
    ]
    summed: dict[str, int] = {}
    for counts in per_transcript:
        for key, value in counts.items():
            summed[key] = summed.get(key, 0) + value
    assert compound_pots(per_transcript) == pytest.approx(pots_score(summed))


def test_pots_rule_ranks_within_a_compound():
    """The only Phase-2 baseline that can. Contrast with the seed-Tm rule."""
    instances = [
        make_instance(transcript="t1", site_counts={"6mer": 1}),
        make_instance(transcript="t2", site_counts={"8mer": 5}),
    ]
    low, high = PotsRule().score(instances)
    assert high > low


#: Real seed-route counts from the full human transcriptome (GENCODE v50), as recorded
#: in docs/phase1_results.md, against siSPOTR's published POTS for the same three seeds.
PHASE1_COUNTS = {
    "clean": {"8mer": 106, "7mer-m8": 553, "7mer-A1": 380, "6mer": 2204},
    "median": {"8mer": 8576, "7mer-m8": 36558, "7mer-A1": 18070, "6mer": 74056},
    "promiscuous": {
        "8mer": 731693, "7mer-m8": 281613, "7mer-A1": 281613, "6mer": 288709,
    },
}
PUBLISHED_POTS = {"clean": 5.2, "median": 249.3, "promiscuous": 5095.5}


def test_pots_reproduces_published_ratios_on_real_transcriptome_counts():
    """§4.2 validated against siSPOTR's own published POTS values.

    siSPOTR reports POTS on a normalised scale we have not identified, so absolute
    agreement is not expected. What *is* expected is that the ratios between guides
    match -- a normalisation is a single multiplicative constant and cancels.

    This is a sharper check than it looks. The unweighted site-count ratios (Phase 1)
    were 42x and 11.5x against published 48x and 20x: errors of -12% and -43%.
    Applying the published weights brings them to within 3%. That improvement is
    attributable to the weights and the site typing together, so this test fails if
    either the 8mer/7mer-m8/7mer-A1/6mer classification or the weight table drifts.
    """
    raw = {name: pots_score(counts) for name, counts in PHASE1_COUNTS.items()}
    order = ["clean", "median", "promiscuous"]
    for low, high in zip(order, order[1:]):
        ours = raw[high] / raw[low]
        theirs = PUBLISHED_POTS[high] / PUBLISHED_POTS[low]
        assert ours == pytest.approx(theirs, rel=0.05), (
            f"{low}->{high}: ours {ours:.2f}x vs published {theirs:.2f}x"
        )


def test_a_single_scale_factor_reconciles_all_three_guides():
    """The corollary: one constant maps our raw POTS onto siSPOTR's scale.

    Across a ~1000-fold range of off-target burden the implied factor varies by under
    3%. If our site typing were wrong for one class, the factor would drift with the
    guides' differing class mixes rather than holding steady.
    """
    factors = [
        pots_score(PHASE1_COUNTS[name]) / PUBLISHED_POTS[name]
        for name in PHASE1_COUNTS
    ]
    mean = sum(factors) / len(factors)
    assert (max(factors) - min(factors)) / mean < 0.05


def test_pots_percentile():
    distribution = [1.0, 2.0, 3.0, 4.0]
    assert pots_percentile(0.5, distribution) == pytest.approx(0.0)
    assert pots_percentile(4.0, distribution) == pytest.approx(100.0)
    assert pots_percentile(2.0, distribution) == pytest.approx(50.0)
    with pytest.raises(PotsError, match="empty distribution"):
        pots_percentile(1.0, [])


# --------------------------------------------------------------------------- #
# Batch-only control
# --------------------------------------------------------------------------- #


def test_compound_describing_features_are_refused():
    for bad in ("guide_gc", "seed_tm", "compound_id", "sirna_chemistry", "pots_score",
                "Guide-GC", "target_gene"):
        with pytest.raises(ControlLeakError, match="must know nothing"):
            assert_context_only([bad])


def test_legitimate_context_features_are_accepted():
    assert_context_only(["experiment", "batch", "cell_system", "dose_band",
                         "timepoint", "platform"])


def test_control_rejects_a_compound_describing_feature_at_construction():
    with pytest.raises(ControlLeakError):
        BatchOnlyControl(features=("batch", "guide_gc"))


def test_control_name_must_be_recognisable():
    with pytest.raises(ControlLeakError, match="must start with"):
        BatchOnlyControl(features=("batch",), name="my_model")


def _dataset():
    """Two compounds spread across two batches -- batch does not identify compound."""
    instances, labels = [], []
    for compound in ("c1", "c2"):
        for batch in ("b1", "b2"):
            for index in range(5):
                instances.append(
                    make_instance(
                        compound=compound,
                        transcript=f"{compound}-{batch}-{index}",
                        context={"batch": batch, "platform": "rnaseq"},
                    )
                )
                # Label driven entirely by batch: the control should find this.
                labels.append(1 if batch == "b1" else 0)
    return instances, labels


def test_control_learns_batch_structure():
    instances, labels = _dataset()
    control = BatchOnlyControl(features=("batch", "platform")).fit(instances, labels)
    scores = control.score(instances)
    assert auroc_of(scores, labels) == pytest.approx(1.0)


def auroc_of(scores, labels):
    from sirna_ot.baselines.metrics import auroc

    return auroc(scores, labels)


def test_control_cannot_see_the_compound():
    """Same context, different compounds and sequences -> identical scores."""
    instances, labels = _dataset()
    control = BatchOnlyControl(features=("batch", "platform")).fit(instances, labels)
    a = make_instance(compound="c1", guide=CLEAN, context={"batch": "b1", "platform": "rnaseq"})
    b = make_instance(
        compound="c99",
        guide=PROMISCUOUS,
        site_counts={"8mer": 9999},
        mismatch_positions=(),
        context={"batch": "b1", "platform": "rnaseq"},
    )
    assert control.score([a]) == control.score([b])


def test_unseen_context_falls_back_to_the_global_rate():
    instances, labels = _dataset()
    control = BatchOnlyControl(features=("batch", "platform")).fit(instances, labels)
    unseen = make_instance(context={"batch": "b_new", "platform": "rnaseq"})
    assert control.score([unseen]) == [pytest.approx(0.5)]


def test_scoring_before_fitting_is_an_error():
    with pytest.raises(ValueError, match="before fit"):
        BatchOnlyControl(features=("batch",)).score([make_instance()])


# --- leakage audit: the subtle failure ------------------------------------- #


def test_audit_detects_one_compound_per_batch():
    instances = [
        make_instance(compound="c1", transcript="t1", context={"batch": "b1"}),
        make_instance(compound="c1", transcript="t2", context={"batch": "b1"}),
        make_instance(compound="c2", transcript="t3", context={"batch": "b2"}),
        make_instance(compound="c2", transcript="t4", context={"batch": "b2"}),
    ]
    assert audit_context_leakage(instances, ["batch"])["batch"] == pytest.approx(1.0)


def test_audit_is_clean_when_batches_mix_compounds():
    instances, _ = _dataset()
    assert audit_context_leakage(instances, ["batch"])["batch"] == pytest.approx(0.0)


def test_strict_fit_refuses_a_batch_that_is_a_compound_in_disguise():
    instances = [
        make_instance(compound="c1", transcript="t1", context={"batch": "b1"}),
        make_instance(compound="c2", transcript="t2", context={"batch": "b2"}),
    ]
    with pytest.raises(ControlLeakError, match="not a compound-blind control"):
        BatchOnlyControl(features=("batch",)).fit(instances, [1, 0])


def test_strict_can_be_waived_deliberately():
    instances = [
        make_instance(compound="c1", transcript="t1", context={"batch": "b1"}),
        make_instance(compound="c2", transcript="t2", context={"batch": "b2"}),
    ]
    control = BatchOnlyControl(features=("batch",)).fit(
        instances, [1, 0], strict=False
    )
    assert control.describe()["n_cells"] == 2


# --------------------------------------------------------------------------- #
# The shared contract
# --------------------------------------------------------------------------- #


def test_evaluation_without_the_control_is_refused():
    """Principle 2: the batch-only control appears in EVERY evaluation."""
    instances, labels = _dataset()
    with pytest.raises(BaselineError, match="batch-only negative control"):
        evaluate_all([SeedTmRule(), PotsRule()], instances, labels, split="holdout")


def test_duplicate_scorer_names_are_refused():
    instances, labels = _dataset()
    with pytest.raises(BaselineError, match="unique"):
        evaluate_all(
            [SeedTmRule(), SeedTmRule(), BatchOnlyControl(features=("batch",))],
            instances,
            labels,
            split="holdout",
        )


def test_all_three_baselines_score_a_held_out_set_end_to_end():
    """§4's acceptance criterion, exercised directly."""
    instances, labels = _dataset()
    control = BatchOnlyControl(features=("batch", "platform")).fit(instances, labels)
    results = evaluate_all(
        [SeedTmRule(), PotsRule(), SiDirectRule(), control],
        instances,
        labels,
        split="holdout-compound",
    )
    assert len(results) == 4
    names = {result.scorer for result in results}
    assert names == {"sidirect_seed_tm", "sispotr_pots", "sidirect_full",
                     "batch_only_control"}
    for result in results:
        assert result.n == len(instances)
        assert result.split == "holdout-compound"
        assert result.split_unit == "compound"
        assert result.n_groups == 2  # two compounds
        payload = result.to_dict()
        assert set(payload) >= {"scorer", "auroc", "retention_at_recall", "n_groups"}


def test_the_control_beats_the_seed_rule_on_a_batch_driven_dataset():
    """A deliberately batch-driven dataset: no sequence rule should win.

    If a sequence-based baseline appeared to beat the control here, something would be
    leaking -- the labels depend on batch and nothing else.
    """
    instances, labels = _dataset()
    control = BatchOnlyControl(features=("batch", "platform")).fit(instances, labels)
    results = {
        result.scorer: result
        for result in evaluate_all(
            [SeedTmRule(), control], instances, labels, split="holdout"
        )
    }
    assert results["batch_only_control"].auroc == pytest.approx(1.0)
    assert results["sidirect_seed_tm"].auroc == pytest.approx(0.5)


def test_interpret_is_blunt_about_failing_to_clear_the_floor():
    control = {"scorer": "batch_only_control", "auroc": 0.80}
    assert "does NOT beat" in interpret(control, {"scorer": "m", "auroc": 0.70})
    assert "unproven" in interpret(control, {"scorer": "m", "auroc": 0.81})
    assert "Clears" in interpret(control, {"scorer": "m", "auroc": 0.90})
    assert "no comparison" in interpret(control, {"scorer": "m", "auroc": None})


def test_non_finite_scores_are_caught_before_they_reach_the_metrics():
    class Broken:
        name = "broken"

        def score(self, instances):
            return [float("nan")] * len(instances)

        def describe(self):
            return {}

    with pytest.raises(BaselineError, match="non-finite"):
        score_instances(Broken(), [make_instance()])


def test_wrong_score_count_is_caught():
    class Short:
        name = "short"

        def score(self, instances):
            return [1.0]

        def describe(self):
            return {}

    with pytest.raises(BaselineError, match="returned 1 score"):
        score_instances(Short(), [make_instance(), make_instance(transcript="t2")])


def test_label_count_mismatch_is_caught():
    with pytest.raises(BaselineError, match="instances but"):
        evaluate_scorer(SeedTmRule(), [make_instance()], [1, 0], split="holdout")

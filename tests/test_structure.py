"""Structure family, accessibility engine and the linear model (§6.1, §6.2).

The engine itself needs a container, so it is exercised through a stub here and marked
`docker` where the real binary is required. The parsing, the absence policy and the
clearance gate all run without one.
"""

from __future__ import annotations

import math

import pytest

from sirna_ot.baselines.base import Instance
from sirna_ot.compliance import ClearanceError
from sirna_ot.enumerate.seed import classify_seed_sites
from sirna_ot.config import load_config
from sirna_ot.features.accessibility import (
    AccessibilityError,
    AccessibilityLookup,
    RNAplfoldEngine,
    UnpairedProfile,
    parse_lunp,
)
from sirna_ot.features.base import ABSENT_FILL, FeatureSet
from sirna_ot.features.structure import StructureFamily, build_lookup, site_requests

LUNP = """#unpaired probabilities
 #i$\tl=1\t2\t3
1\t0.900000\tNA\tNA
2\t0.800000\t0.700000\tNA
3\t0.600000\t0.500000\t0.400000
4\t0.300000\t0.200000\t0.100000
"""

# A guide whose seed (positions 2-8) is TACGCGC. Target-sense core = revcomp(TACGCG).
GUIDE = "ATACGCGCGCATCTGACTGTA"


def _research_config():
    return load_config(
        "public", overrides={"compliance": {"research_only_enabled": ["viennarna"]}}
    )


# --------------------------------------------------------------------------- #
# Parsing
# --------------------------------------------------------------------------- #


def test_parse_lunp_reads_rows_and_columns():
    profile = parse_lunp(LUNP, transcript_id="T1")
    assert profile.length == 4
    assert profile.max_unpaired == 3
    assert profile.unpaired(1, 1) == pytest.approx(0.9)
    assert profile.unpaired(3, 3) == pytest.approx(0.4)


def test_na_entries_are_absent_not_zero():
    """`l > i` is undefined, not 'certainly paired'."""
    profile = parse_lunp(LUNP, transcript_id="T1")
    assert profile.unpaired(1, 2) is None
    assert profile.unpaired(2, 3) is None


def test_out_of_range_requests_return_none():
    profile = parse_lunp(LUNP, transcript_id="T1")
    assert profile.unpaired(3, 99) is None   # beyond max_unpaired
    assert profile.unpaired(999, 1) is None  # beyond the sequence
    assert profile.unpaired(1, 0) is None


def test_empty_output_is_an_error_not_an_empty_profile():
    with pytest.raises(AccessibilityError, match="no unpaired probabilities"):
        parse_lunp("#unpaired probabilities\n", transcript_id="T1")


def test_nan_is_treated_as_absent():
    profile = UnpairedProfile(
        transcript_id="T", length=1, max_unpaired=1,
        values={1: {1: float("nan")}},
    )
    assert profile.unpaired(1, 1) is None


# --------------------------------------------------------------------------- #
# Clearance gate on the engine
# --------------------------------------------------------------------------- #


def test_engine_refuses_to_construct_without_a_declaration():
    """Gate 2 of §5.1, at the point of use."""
    with pytest.raises(ClearanceError, match="was not declared"):
        RNAplfoldEngine(config=load_config("public"))


def test_engine_constructs_when_declared():
    engine = RNAplfoldEngine(config=_research_config())
    assert "RESEARCH-ONLY" in engine.describe()["clearance"]


def test_engine_is_pinned_by_digest_not_tag():
    """A tag can be re-pushed; reproducibility (principle 4) depends on a digest."""
    assert "@sha256:" in RNAplfoldEngine(config=_research_config()).image


# --------------------------------------------------------------------------- #
# Lookup
# --------------------------------------------------------------------------- #


def test_lookup_distinguishes_unfolded_from_unmeasured():
    lookup = AccessibilityLookup()
    lookup.add_profile(parse_lunp(LUNP, transcript_id="T1"), [(3, 3)])
    assert lookup.has_transcript("T1")
    assert not lookup.has_transcript("T2")
    assert lookup.unpaired("T1", 3, 3) == pytest.approx(0.4)
    assert lookup.unpaired("T1", 1, 2) is None


def test_lookup_roundtrips_through_disk(tmp_path):
    lookup = AccessibilityLookup()
    lookup.add_profile(parse_lunp(LUNP, transcript_id="T1"), [(3, 3), (2, 1)])
    path = tmp_path / "acc.tsv"
    lookup.save(path)
    back = AccessibilityLookup.load(path)
    assert back.values == lookup.values
    assert back.transcripts == lookup.transcripts


def test_a_folded_transcript_with_no_values_survives_the_roundtrip(tmp_path):
    """Otherwise it would read back as 'never folded', which means the opposite."""
    lookup = AccessibilityLookup(values={}, transcripts={"T_empty"})
    path = tmp_path / "acc.tsv"
    lookup.save(path)
    assert AccessibilityLookup.load(path).has_transcript("T_empty")


def test_saved_file_is_byte_identical_for_the_same_input(tmp_path):
    a, b = tmp_path / "a.tsv", tmp_path / "b.tsv"
    first = AccessibilityLookup(
        values={("T2", 5, 1): 0.5, ("T1", 3, 3): 0.4}, transcripts={"T1", "T2"}
    )
    second = AccessibilityLookup(
        values={("T1", 3, 3): 0.4, ("T2", 5, 1): 0.5}, transcripts={"T2", "T1"}
    )
    first.save(a)
    second.save(b)
    assert a.read_bytes() == b.read_bytes()


# --------------------------------------------------------------------------- #
# Site requests
# --------------------------------------------------------------------------- #


def test_site_requests_cover_the_site_and_its_context():
    region = "AAAA" + "CGCGTA" + "AAAA"  # revcomp(TACGCG) = CGCGTA
    requests = site_requests(GUIDE, region, context_lengths=(1, 8))
    assert requests, "expected at least one seed site"
    lengths = {length for _, length in requests}
    assert {1, 8} <= lengths


def test_no_sites_means_no_requests():
    assert site_requests(GUIDE, "TTTTTTTTTTTTTTTTTTTT") == []


# --------------------------------------------------------------------------- #
# The family's absence policy — the part most likely to go wrong silently
# --------------------------------------------------------------------------- #


def _family(lookup, utrs):
    return StructureFamily(lookup=lookup, utrs=utrs, context_lengths=(1, 8))


def test_an_unfolded_transcript_is_flagged_as_such():
    family = _family(AccessibilityLookup(), {"T1": "ACGT" * 10})
    values = family.compute(Instance(compound_id="c", transcript_id="T1", guide=GUIDE))
    assert values["struct_unfolded"] == 1.0
    assert values["struct_present"] == 0.0
    assert values["struct_site_acc_max"] == ABSENT_FILL


def test_a_folded_transcript_with_no_site_is_different_from_an_unfolded_one():
    """'nothing to be accessible' and 'we did not look' are opposites."""
    lookup = AccessibilityLookup(transcripts={"T1"})
    family = _family(lookup, {"T1": "TTTTTTTTTTTTTTTTTTTT"})
    values = family.compute(Instance(compound_id="c", transcript_id="T1", guide=GUIDE))
    assert values["struct_unfolded"] == 0.0     # we DID look
    assert values["struct_present"] == 0.0      # and found nothing
    assert values["struct_n_sites_scored"] == 0.0


def test_a_scored_site_reports_its_accessibility():
    region = "AAAA" + "CGCGTA" + "AAAA"
    requests = site_requests(GUIDE, region, context_lengths=(1, 8))
    lookup = AccessibilityLookup(transcripts={"T1"})
    for end, length in requests:
        lookup.values[("T1", end, length)] = 0.42
    family = _family(lookup, {"T1": region})
    values = family.compute(Instance(compound_id="c", transcript_id="T1", guide=GUIDE))
    assert values["struct_present"] == 1.0
    assert values["struct_unfolded"] == 0.0
    assert values["struct_site_acc_max"] == pytest.approx(0.42)
    assert values["struct_n_sites_scored"] >= 1.0


def test_max_reports_the_most_accessible_of_several_sites():
    region = "AAAA" + "CGCGTA" + "AAAAAAAA" + "CGCGTA" + "AAAA"
    requests = sorted(set(site_requests(GUIDE, region, context_lengths=(1, 8))))
    lookup = AccessibilityLookup(transcripts={"T1"})
    # Give the two sites different accessibilities.
    ends = sorted({end for end, _ in requests})
    for end, length in requests:
        lookup.values[("T1", end, length)] = 0.1 if end == ends[0] else 0.9
    family = _family(lookup, {"T1": region})
    values = family.compute(Instance(compound_id="c", transcript_id="T1", guide=GUIDE))
    assert values["struct_site_acc_max"] == pytest.approx(0.9)
    assert values["struct_site_acc_mean"] < values["struct_site_acc_max"]


def test_every_column_is_finite_in_every_branch():
    """FeatureSet.build rejects non-finite values; prove no branch can emit one."""
    region = "AAAA" + "CGCGTA" + "AAAA"
    cases = [
        (_family(AccessibilityLookup(), {"T1": region}), "T1"),                     # unfolded
        (_family(AccessibilityLookup(transcripts={"T1"}), {"T1": "TTTT"}), "T1"),   # no site
        (_family(AccessibilityLookup(transcripts={"T1"}), {}), "T1"),               # no UTR
    ]
    for family, transcript in cases:
        values = family.compute(
            Instance(compound_id="c", transcript_id=transcript, guide=GUIDE)
        )
        assert set(values) == set(family.columns)
        assert all(math.isfinite(v) for v in values.values())


def test_the_family_declares_its_research_only_provenance():
    family = _family(AccessibilityLookup(), {})
    assert "RESEARCH-ONLY" in family.describe()["clearance"]


# --------------------------------------------------------------------------- #
# build_lookup
# --------------------------------------------------------------------------- #


class _StubEngine:
    """Returns a flat profile, so build_lookup can be tested without a container."""

    name = "stub"

    def __init__(self, value=0.5):
        self.value = value
        self.seen: list[str] = []

    def profiles(self, sequences):
        for transcript_id, sequence in sequences:
            self.seen.append(transcript_id)
            yield UnpairedProfile(
                transcript_id=transcript_id,
                length=len(sequence),
                max_unpaired=15,
                values={
                    i: {l: self.value for l in range(1, 16)}
                    for i in range(1, len(sequence) + 1)
                },
            )

    def describe(self):
        return {"engine": "stub"}


def test_build_lookup_folds_only_transcripts_with_sites():
    region = "AAAA" + "CGCGTA" + "AAAA"
    utrs = {"with_site": region, "no_site": "TTTTTTTTTTTT"}
    engine = _StubEngine()
    lookup = build_lookup(engine, {"with_site": [GUIDE], "no_site": [GUIDE]}, utrs)
    assert engine.seen == ["with_site"]
    assert lookup.has_transcript("with_site")
    assert not lookup.has_transcript("no_site")


def test_build_lookup_is_deterministic_in_order():
    region = "AAAA" + "CGCGTA" + "AAAA"
    utrs = {f"T{i}": region for i in range(5)}
    guides = {t: [GUIDE] for t in utrs}
    first, second = _StubEngine(), _StubEngine()
    build_lookup(first, guides, utrs)
    build_lookup(second, dict(reversed(list(guides.items()))), utrs)
    assert first.seen == second.seen == sorted(utrs)


# --------------------------------------------------------------------------- #
# Integration with FeatureSet / ablation
# --------------------------------------------------------------------------- #


def test_structure_can_be_ablated_out_of_a_feature_set():
    from sirna_ot.features.sequence import SequenceFeatures

    region = "AAAA" + "CGCGTA" + "AAAA"
    full = FeatureSet(
        families=(SequenceFeatures(), _family(AccessibilityLookup(), {"T1": region}))
    )
    assert "structure" in full.names
    without = full.without("structure")
    assert "structure" not in without.names
    assert not any(c.startswith("struct_") for c in without.columns)
    # And leave-one-out yields it.
    assert "structure" in dict(full.ablations())


@pytest.mark.docker
def test_rnaplfold_runs_for_real():
    engine = RNAplfoldEngine(config=_research_config(), batch_size=4)
    sequences = [("T1", "GCAUCUGACUGUAGCAUCUGACUGUAAAAAAAGGGCCCAAAUUUGGGCCC")]
    profiles = list(engine.profiles(sequences))
    assert len(profiles) == 1
    profile = profiles[0]
    assert profile.transcript_id == "T1"
    value = profile.unpaired(20, 1)
    assert value is not None and 0.0 <= value <= 1.0


# --------------------------------------------------------------------------- #
# Precomputed features — correctness of the ablation's cost optimisation
# --------------------------------------------------------------------------- #


def _instances(n=12):
    return [
        Instance(
            compound_id=f"c{i % 3}",
            transcript_id=f"t{i}",
            guide=GUIDE,
            project_id=f"P{i % 2}",
            context={"batch": "b1"},
        )
        for i in range(n)
    ]


def test_precomputed_matches_building_per_call():
    """The optimisation must not change any number it produces."""
    from sirna_ot.features.sequence import SequenceFeatures
    from sirna_ot.models.feature_scorer import PrecomputedFeatures

    instances = _instances()
    feature_set = FeatureSet(families=(SequenceFeatures(),))
    direct = feature_set.build(instances)
    precomputed = PrecomputedFeatures.build(feature_set, instances)
    indices = precomputed.column_indices(feature_set.columns)
    rows = precomputed.rows_for(instances, indices)
    for row_index, expected in enumerate(direct.rows):
        for column_index, value in enumerate(expected):
            assert rows[row_index][column_index] == pytest.approx(value)


def test_precomputed_respects_a_subset_and_its_order():
    from sirna_ot.features.sequence import SequenceFeatures
    from sirna_ot.models.feature_scorer import PrecomputedFeatures

    instances = _instances()
    feature_set = FeatureSet(families=(SequenceFeatures(),))
    precomputed = PrecomputedFeatures.build(feature_set, instances)
    wanted = (feature_set.columns[5], feature_set.columns[1])
    rows = precomputed.rows_for(instances, precomputed.column_indices(wanted))
    assert rows.shape == (len(instances), 2)
    full = precomputed.rows_for(
        instances, precomputed.column_indices(feature_set.columns)
    )
    assert rows[0][0] == pytest.approx(full[0][5])
    assert rows[0][1] == pytest.approx(full[0][1])


def test_precomputed_scores_a_fold_subset_by_identity_not_position():
    """The harness hands each fold a subset; row lookup must follow the instance."""
    from sirna_ot.features.sequence import SequenceFeatures
    from sirna_ot.models.feature_scorer import PrecomputedFeatures

    instances = _instances()
    feature_set = FeatureSet(families=(SequenceFeatures(),))
    precomputed = PrecomputedFeatures.build(feature_set, instances)
    indices = precomputed.column_indices(feature_set.columns)
    subset = [instances[7], instances[2]]
    rows = precomputed.rows_for(subset, indices)
    full = precomputed.rows_for(instances, indices)
    assert rows[0][3] == pytest.approx(full[7][3])
    assert rows[1][3] == pytest.approx(full[2][3])


def test_an_unknown_instance_is_refused():
    from sirna_ot.features.sequence import SequenceFeatures
    from sirna_ot.models.feature_scorer import PrecomputeError, PrecomputedFeatures

    feature_set = FeatureSet(families=(SequenceFeatures(),))
    precomputed = PrecomputedFeatures.build(feature_set, _instances())
    stranger = Instance(compound_id="zz", transcript_id="zz", guide=GUIDE)
    with pytest.raises(PrecomputeError, match="not in the precomputed set"):
        precomputed.rows_for([stranger], precomputed.column_indices(feature_set.columns))


def test_precomputed_scorer_refits_without_mutating():
    from sirna_ot.features.sequence import SequenceFeatures
    from sirna_ot.models.feature_scorer import PrecomputedFeatures, PrecomputedScorer

    instances = _instances(20)
    labels = [i % 2 for i in range(20)]
    feature_set = FeatureSet(families=(SequenceFeatures(),))
    precomputed = PrecomputedFeatures.build(feature_set, instances)
    scorer = PrecomputedScorer(
        precomputed=precomputed, columns=feature_set.columns, name="lin_test"
    )
    fitted = scorer.refit(instances, labels)
    assert fitted is not scorer
    assert scorer.model is None          # original untouched across folds
    assert len(fitted.score(instances[:5])) == 5


# --------------------------------------------------------------------------- #
# Coordinate convention — the off-by-one that agrees with itself
# --------------------------------------------------------------------------- #


def test_site_requests_use_the_sites_own_last_base():
    """SeedSite coordinates are 1-based inclusive; _lunp rows are 1-based positions.

    This is the bug class that does not announce itself: if `site_requests` and
    `StructureFamily.compute` both add the same offset, they agree with each other,
    every key resolves, nothing errors -- and every value describes a window shifted
    off the real site. So this asserts against the SITE, not against the other half of
    the code.
    """
    region = "TTTT" + "G" + "CGCGTA" + "A" + "TTTT"
    sites = classify_seed_sites(GUIDE, region)
    assert len(sites) == 1
    site = sites[0]
    assert (site.start, site.end, site.length) == (5, 12, 8)
    # The planted 8mer really does occupy 1-based 5..12.
    assert region[site.start - 1 : site.end] == "GCGCGTAA"

    requests = site_requests(GUIDE, region, context_lengths=(1, 8))
    ends = {end for end, _ in requests}
    assert ends == {site.end}, f"expected row {site.end}, got {ends}"
    assert (site.end, site.length) in requests


def test_a_site_at_the_very_end_of_the_utr_is_still_scored():
    """An off-by-one here runs past the sequence and silently drops the site."""
    region = "TTTT" + "G" + "CGCGTA" + "A"   # 8mer ends at the final base
    sites = classify_seed_sites(GUIDE, region)
    assert sites and sites[0].end == len(region)
    requests = site_requests(GUIDE, region, context_lengths=(1,))
    assert all(end <= len(region) for end, _ in requests)

    lookup = AccessibilityLookup(transcripts={"T1"})
    for end, length in requests:
        lookup.values[("T1", end, length)] = 0.77
    family = StructureFamily(lookup=lookup, utrs={"T1": region}, context_lengths=(1,))
    values = family.compute(Instance(compound_id="c", transcript_id="T1", guide=GUIDE))
    assert values["struct_present"] == 1.0
    assert values["struct_site_acc_max"] == pytest.approx(0.77)


def test_family_reads_the_position_the_precompute_wrote():
    """End-to-end on a profile whose values encode their own position.

    unpaired(i, l) = i/1000 + l/100, so a shifted read produces a different number
    rather than a missing key.
    """
    region = "TTTT" + "G" + "CGCGTA" + "A" + "TTTT"
    site = classify_seed_sites(GUIDE, region)[0]
    profile = UnpairedProfile(
        transcript_id="T1",
        length=len(region),
        max_unpaired=15,
        values={
            i: {l: i / 1000 + l / 100 for l in range(1, 16)}
            for i in range(1, len(region) + 1)
        },
    )
    lookup = AccessibilityLookup()
    lookup.add_profile(profile, site_requests(GUIDE, region, context_lengths=(1,)))
    family = StructureFamily(lookup=lookup, utrs={"T1": region}, context_lengths=(1,))
    values = family.compute(Instance(compound_id="c", transcript_id="T1", guide=GUIDE))
    assert values["struct_site_acc_max"] == pytest.approx(
        site.end / 1000 + site.length / 100
    )
    assert values["struct_u1_max"] == pytest.approx(site.end / 1000 + 1 / 100)


# --------------------------------------------------------------------------- #
# Presence vs accessibility — keeping the seed signal out of the structure claim
# --------------------------------------------------------------------------- #


def test_presence_and_accessibility_partition_the_columns():
    """Disjoint and complete, or an ablation over them double-counts or loses a column."""
    from sirna_ot.features.structure import PRESENCE_COLUMNS

    kwargs = dict(lookup=AccessibilityLookup(), utrs={})
    whole = StructureFamily(**kwargs, group="all").columns
    presence = StructureFamily(**kwargs, group="presence", name="p").columns
    access = StructureFamily(**kwargs, group="accessibility", name="a").columns
    assert set(presence) & set(access) == set()
    assert set(presence) | set(access) == set(whole)
    assert set(presence) == set(PRESENCE_COLUMNS)


def test_accessibility_group_carries_no_site_count():
    """The confound this split exists to remove.

    struct_present is a seed-site indicator. Leaving it inside a family called
    "structure" made the first ablation report the seed signal -- already measured at
    RR 2.85 -- as though openness had produced it.
    """
    access = StructureFamily(
        lookup=AccessibilityLookup(), utrs={}, group="accessibility", name="a"
    )
    assert not any(c in access.columns for c in
                   ("struct_present", "struct_n_sites_scored", "struct_unfolded"))
    assert all(c.startswith("struct_") for c in access.columns)


def test_each_group_computes_exactly_its_own_columns():
    region = "TTTT" + "G" + "CGCGTA" + "A" + "TTTT"
    site = classify_seed_sites(GUIDE, region)[0]
    lookup = AccessibilityLookup(transcripts={"T1"})
    for end, length in site_requests(GUIDE, region, context_lengths=(1, 8, 15)):
        lookup.values[("T1", end, length)] = 0.5
    instance = Instance(compound_id="c", transcript_id="T1", guide=GUIDE)
    for group in ("all", "presence", "accessibility"):
        family = StructureFamily(
            lookup=lookup, utrs={"T1": region}, group=group, name=f"s_{group}"
        )
        values = family.compute(instance)
        assert set(values) == set(family.columns), group
        assert all(math.isfinite(v) for v in values.values()), group
    # And the shared computation agrees across groups.
    whole = StructureFamily(lookup=lookup, utrs={"T1": region}, group="all").compute(instance)
    access = StructureFamily(
        lookup=lookup, utrs={"T1": region}, group="accessibility", name="a"
    ).compute(instance)
    for column, value in access.items():
        assert whole[column] == pytest.approx(value)


def test_an_unknown_group_is_refused():
    from sirna_ot.features.structure import StructureError

    with pytest.raises(StructureError, match="unknown group"):
        StructureFamily(lookup=AccessibilityLookup(), utrs={}, group="structure")


def test_the_three_families_form_a_valid_feature_set():
    from sirna_ot.features.sequence import SequenceFeatures

    kwargs = dict(lookup=AccessibilityLookup(), utrs={})
    feature_set = FeatureSet(families=(
        SequenceFeatures(),
        StructureFamily(**kwargs, group="presence", name="site_presence"),
        StructureFamily(**kwargs, group="accessibility", name="accessibility"),
    ))
    assert feature_set.names == ("sequence", "site_presence", "accessibility")
    # Leave-one-out now includes the comparison that answers the hypothesis.
    assert "accessibility" in dict(feature_set.ablations())
    without = feature_set.without("accessibility")
    assert not any(c.startswith("struct_site_acc") for c in without.columns)
    assert "struct_present" in without.columns   # presence survives, as intended

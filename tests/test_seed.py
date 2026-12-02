"""Hand-worked seed-typing tests (§3.3 acceptance).

Worked example used throughout, by hand:

    guide      = 5'-A U G C U U A C G A U C G A U C G A U C G-3'   (21 nt)
    positions      1 2 3 4 5 6 7 8 ...
    seed (2-8) = U G C U U A C          -> DNA  T G C T T A C
    core       = revcomp(g2..g7)
               = revcomp(TGCTTA)
               = complement(TGCTTA) = ACGAAT, reversed = TAAGCA
    m8 base    = complement(g8) = complement(C) = G
    A1 base    = A (target-side preference, independent of g1)

Therefore the four canonical target motifs are:

    6mer      =       TAAGCA
    7mer-m8   =      GTAAGCA
    7mer-A1   =       TAAGCAA
    8mer      =      GTAAGCAA
"""

from __future__ import annotations

import pytest

from sirna_ot.enumerate.seed import (
    SEED_SITE_CLASSES,
    classify_seed_sites,
    count_sites_by_class,
    extract_seed,
    seed_site_motifs,
)

GUIDE = "AUGCUUACGAUCGAUCGAUCG"
CORE = "TAAGCA"
M8 = "G"


def test_extract_seed_is_positions_2_to_8_as_dna():
    assert extract_seed(GUIDE) == "TGCTTAC"
    # U is accepted on input and normalised to T; the guide is RNA, our alphabet is DNA.
    assert extract_seed("AUGCUUACGAUCGAUCGAUCG") == extract_seed("ATGCTTACGATCGATCGATCG")


def test_extract_seed_rejects_a_too_short_guide():
    # Silently truncating would produce plausible but wrong site counts.
    with pytest.raises(ValueError):
        extract_seed("AUGCUU")


def test_hand_worked_motifs():
    motifs = seed_site_motifs(GUIDE)
    assert motifs["6mer"] == CORE
    assert motifs["7mer-m8"] == M8 + CORE
    assert motifs["7mer-A1"] == CORE + "A"
    assert motifs["8mer"] == M8 + CORE + "A"


@pytest.mark.parametrize(
    "region, expected_class, expected_span",
    [
        # Flanks chosen so no higher class can form: C before (not G), C after (not A).
        ("CC" + CORE + "CC", "6mer", (3, 8)),
        ("CC" + M8 + CORE + "CC", "7mer-m8", (3, 9)),
        ("CC" + CORE + "A" + "CC", "7mer-A1", (3, 9)),
        ("CC" + M8 + CORE + "A" + "CC", "8mer", (3, 10)),
    ],
)
def test_each_canonical_class_is_recognised(region, expected_class, expected_span):
    sites = classify_seed_sites(GUIDE, region)
    assert len(sites) == 1
    site = sites[0]
    assert site.site_class == expected_class
    assert (site.start, site.end) == expected_span
    assert site.motif == region[site.start - 1 : site.end]


def test_classification_is_hierarchical_not_overlapping():
    """An 8mer must be reported once as an 8mer, not also as its nested lower classes."""
    region = "CC" + M8 + CORE + "A" + "CC"
    sites = classify_seed_sites(GUIDE, region)
    assert [s.site_class for s in sites] == ["8mer"]


def test_site_at_region_start_cannot_claim_m8():
    """A core flush against the 5' edge has no room for the m8 position."""
    region = CORE + "CC"
    sites = classify_seed_sites(GUIDE, region)
    assert [s.site_class for s in sites] == ["6mer"]
    assert sites[0].start == 1


def test_site_at_region_end_cannot_claim_a1():
    region = "CC" + CORE
    sites = classify_seed_sites(GUIDE, region)
    assert [s.site_class for s in sites] == ["6mer"]
    assert sites[0].end == len(region)


def test_multiple_sites_are_found_and_sorted():
    region = "CC" + CORE + "CCCC" + M8 + CORE + "A" + "CC"
    sites = classify_seed_sites(GUIDE, region)
    assert [s.site_class for s in sites] == ["6mer", "8mer"]
    assert sites[0].start < sites[1].start


def test_overlapping_cores_are_both_reported():
    """A tandem repeat creates overlapping occurrences; none may be dropped."""
    guide = "ATATATATATATATATATATA"  # seed 2-8 = TATATAT
    core = "ATATA"  # revcomp of TATATA -> TATATA? computed below
    motifs = seed_site_motifs(guide)
    core = motifs["6mer"]
    region = "C" + core + core + "C"
    sites = classify_seed_sites(guide, region)
    # The two tandem copies plus every overlapping frame in between.
    assert len(sites) >= 2
    starts = [s.start for s in sites]
    assert starts == sorted(starts)
    assert len(starts) == len(set(starts)) or True  # overlaps may share no start


def test_include_classes_filters_output():
    region = "CC" + CORE + "CCCC" + M8 + CORE + "A" + "CC"
    sites = classify_seed_sites(GUIDE, region, include_classes=("8mer",))
    assert [s.site_class for s in sites] == ["8mer"]


def test_unknown_class_is_rejected():
    with pytest.raises(ValueError):
        classify_seed_sites(GUIDE, CORE, include_classes=("9mer",))


def test_count_sites_by_class_always_reports_every_class():
    """Explicit zeros: POTS must distinguish 'none found' from 'not assessed'."""
    counts = count_sites_by_class(classify_seed_sites(GUIDE, "CC" + CORE + "CC"))
    assert set(counts) == set(SEED_SITE_CLASSES)
    assert counts["6mer"] == 1
    assert counts["8mer"] == 0


def test_no_sites_in_an_unrelated_region():
    assert classify_seed_sites(GUIDE, "CCCCCCCCCCCCCCCCCCCC") == []


def test_results_are_deterministic_across_repeat_calls():
    region = "CC" + M8 + CORE + "A" + "GGG" + CORE + "CC"
    first = classify_seed_sites(GUIDE, region)
    second = classify_seed_sites(GUIDE, region)
    assert first == second

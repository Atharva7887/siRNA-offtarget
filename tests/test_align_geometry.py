"""Alignment geometry tests (§3.3).

These run without Docker: they exercise the SAM/MD/CIGAR interpretation directly, which
is where the subtle errors live. The container itself is covered by a separate smoke
test marked ``docker``.

Worked example
--------------
    guide        = 5'-ACGTACGTACGTACGTACGTA-3'      (21 nt)
    revcomp      =    TACGTACGTACGTACGTACGT

For a reverse-strand hit the aligner prints SEQ = revcomp(guide). Alignment index 0 is
therefore guide position 21, and alignment index 10 is guide position 11. Every
assertion below pins that mapping, because getting it wrong would silently mirror every
reported position — a seed-region mismatch would appear at the 3' end.
"""

from __future__ import annotations

import pytest

from sirna_ot.enumerate.align import (
    geometry_from_alignment,
    parse_cigar,
    parse_md,
    parse_reference_name,
    score_budget,
)

GUIDE = "ACGTACGTACGTACGTACGTA"
SEQ_RC = "TACGTACGTACGTACGTACGT"  # revcomp(GUIDE), as SAM prints it for a reverse hit
POS = 101


def geom(cigar: str, md: str, seq: str = SEQ_RC, reverse: bool = True):
    return geometry_from_alignment(seq=seq, cigar=cigar, md=md, pos=POS, reverse=reverse)


# ----------------------------------------------------------------- tokenisers


def test_parse_cigar():
    assert parse_cigar("10M1D11M") == [(10, "M"), (1, "D"), (11, "M")]
    assert parse_cigar("*") == []


def test_parse_cigar_rejects_malformed():
    with pytest.raises(ValueError):
        parse_cigar("10M?")


def test_parse_md():
    assert parse_md("21") == [("match", 21)]
    assert parse_md("10A10") == [("match", 10), ("mismatch", "A"), ("match", 10)]
    assert parse_md("10^AC11") == [("match", 10), ("del", "AC"), ("match", 11)]


def test_parse_md_rejects_malformed():
    with pytest.raises(ValueError):
        parse_md("10A?10")


# ----------------------------------------------------------------- geometry


def test_perfect_match_has_no_events_and_correct_span():
    g = geom("21M", "21")
    assert g.mismatches == () and g.wobbles == () and g.bulges == ()
    assert (g.ref_start, g.ref_end) == (POS, POS + 20)


def test_mismatch_position_is_reported_in_guide_coordinates():
    # MD "10A10": alignment index 10 -> guide position 21 - 10 = 11.
    g = geom("21M", "10A10")
    assert len(g.mismatches) == 1
    mismatch = g.mismatches[0]
    assert mismatch.guide_position == 11
    # SEQ[10] == 'C', so the guide base is complement('C') == 'G'.
    assert mismatch.guide_base == "G"
    assert mismatch.target_base == "A"
    assert g.wobbles == ()


def test_guide_g_opposite_target_u_is_a_wobble_not_a_mismatch():
    # Same column, but the target base is T(=U): G:U is a legal wobble pair.
    g = geom("21M", "10T10")
    assert g.mismatches == ()
    assert len(g.wobbles) == 1
    wobble = g.wobbles[0]
    assert wobble.kind == "G:U"
    assert wobble.guide_position == 11
    assert (wobble.guide_base, wobble.target_base) == ("G", "T")


def test_guide_u_opposite_target_g_is_the_other_wobble():
    # Alignment index 9: SEQ[9] == 'A' -> guide base 'T'(=U); target 'G' -> U:G.
    g = geom("21M", "9G11")
    assert g.mismatches == ()
    assert [w.kind for w in g.wobbles] == ["U:G"]
    assert g.wobbles[0].guide_position == 21 - 9


def test_target_side_bulge_is_labelled_target():
    # A reference base with no partner in the guide.
    g = geom("10M1D11M", "10^A11")
    assert len(g.bulges) == 1
    bulge = g.bulges[0]
    assert bulge.side == "target"
    assert bulge.length == 1
    assert bulge.guide_position == 11
    # The reference span is one longer than the read.
    assert g.ref_end - g.ref_start + 1 == 22


def test_guide_side_bulge_is_labelled_guide():
    # An extra guide base with no partner in the target.
    g = geom("10M1I10M", "20")
    assert len(g.bulges) == 1
    assert g.bulges[0].side == "guide"
    assert g.bulges[0].length == 1
    assert g.ref_end - g.ref_start + 1 == 20


def test_guide_and_target_bulges_are_distinguishable():
    """Penso-Dolfin et al. 2026: the two are not interchangeable, so we never merge them."""
    target_side = geom("10M1D11M", "10^A11").bulges[0]
    guide_side = geom("10M1I10M", "20").bulges[0]
    assert target_side.side != guide_side.side


def test_md_must_account_for_every_aligned_base():
    """A truncated MD is a corrupt record; it must not be silently half-parsed."""
    with pytest.raises(ValueError, match="MD:Z ended"):
        geom("21M", "3A6T9")  # sums to 20 against a 21 nt read


def test_mixed_mismatch_and_wobble_are_separated_and_each_list_sorted():
    # 3 + 1 + 6 + 1 + 10 = 21.
    #   index 3  -> guide pos 18, SEQ[3]='G' -> guide 'C' vs target 'A' -> mismatch
    #   index 10 -> guide pos 11, SEQ[10]='C' -> guide 'G' vs target 'T' -> G:U wobble
    g = geom("21M", "3A6T10")
    assert [(m.guide_position, m.guide_base, m.target_base) for m in g.mismatches] == [
        (18, "C", "A")
    ]
    assert [(w.guide_position, w.kind) for w in g.wobbles] == [(11, "G:U")]
    assert [m.guide_position for m in g.mismatches] == sorted(
        m.guide_position for m in g.mismatches
    )
    assert [w.guide_position for w in g.wobbles] == sorted(
        w.guide_position for w in g.wobbles
    )


def test_wobbles_are_not_counted_against_the_mismatch_limit():
    """A wobble-rich hit must survive filtering that a mismatch-rich one would not."""
    # SEQ[2] and SEQ[10] are both 'C', so the guide carries G at both columns;
    # against target T each is a G:U wobble. 2 + 1 + 7 + 1 + 10 = 21.
    g = geom("21M", "2T7T10")
    assert len(g.mismatches) == 0
    assert [(w.guide_position, w.kind) for w in g.wobbles] == [(11, "G:U"), (19, "G:U")]


def test_a_non_wobble_mismatch_at_the_same_column_is_still_a_mismatch():
    """C:U is not a wobble. Only G:U and U:G are."""
    g = geom("21M", "3T17")  # SEQ[3]='G' -> guide 'C', target 'T'
    assert [(m.guide_position, m.guide_base, m.target_base) for m in g.mismatches] == [
        (18, "C", "T")
    ]
    assert g.wobbles == ()


def test_forward_orientation_uses_direct_coordinates():
    # Not produced under --nofw, but the mapping must still be correct if it appears.
    g = geometry_from_alignment(
        seq=GUIDE, cigar="21M", md="10A10", pos=POS, reverse=False
    )
    assert g.mismatches[0].guide_position == 11


def test_md_shorter_than_cigar_is_an_error():
    with pytest.raises(ValueError):
        geom("21M", "5")


# ----------------------------------------------------------------- helpers


def test_parse_reference_name_handles_gencode_and_plain():
    gencode = "ENST00000641515.2|ENSG00000186092.7|OTTHUMG1|OTTHUMT1|OR4F5-201|OR4F5|2618|"
    assert parse_reference_name(gencode) == (
        "ENST00000641515.2",
        "ENSG00000186092.7",
        "OR4F5",
    )
    assert parse_reference_name("ENSRNOT00000001") == ("ENSRNOT00000001", "", "")


def test_score_budget_includes_wobble_headroom_and_gaps():
    # Without wobble headroom a 3-mismatch + 1-wobble hit scores below threshold.
    strict = score_budget(3, wobble_budget=0, allow_bulges=False, max_bulge_length=1)
    lenient = score_budget(3, wobble_budget=2, allow_bulges=False, max_bulge_length=1)
    assert strict == 18
    assert lenient == 30
    with_gaps = score_budget(3, wobble_budget=2, allow_bulges=True, max_bulge_length=1)
    assert with_gaps == 30 + 5 + 3

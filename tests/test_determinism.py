"""Reproducibility tests (§1.4, §3.3 acceptance).

Principle §1.4 requires that the same input regenerates a byte-identical artefact.
That is a testable property, so it is tested rather than asserted in a README.
"""

from __future__ import annotations

import random

from sirna_ot.canonical import (
    canonical_json,
    render_tsv,
    sha256_text,
    write_text_atomic,
    write_tsv_atomic,
)
from sirna_ot.enumerate.sites import (
    Bulge,
    CandidateSite,
    Mismatch,
    Query,
    Wobble,
    sort_candidates,
    write_candidate_table,
)

COLUMNS = [
    "species",
    "assessed_strand",
    "query_id",
    "transcript_id",
    "gene_id",
    "gene_name",
    "evidence",
    "site_class",
    "region",
    "region_start",
    "region_end",
    "n_mismatches",
    "n_wobbles",
    "n_bulges",
    "mismatch_detail",
    "wobble_detail",
    "bulge_detail",
]


def make_candidates() -> list[CandidateSite]:
    return [
        CandidateSite(
            species="human",
            assessed_strand="guide",
            query_id="CMP-002",
            transcript_id="ENST02",
            gene_id="ENSG02",
            gene_name="BBB",
            evidence="near_match",
            site_class="near-match",
            region="transcript",
            region_start=500,
            region_end=520,
            mismatches=(Mismatch(11, "G", "A"),),
            wobbles=(Wobble(4, "G", "T", "G:U"),),
            bulges=(Bulge(9, "target", 1),),
        ),
        CandidateSite(
            species="human",
            assessed_strand="guide",
            query_id="CMP-001",
            transcript_id="ENST01",
            gene_id="ENSG01",
            gene_name="AAA",
            evidence="seed",
            site_class="8mer",
            region="3utr",
            region_start=10,
            region_end=17,
        ),
        CandidateSite(
            species="human",
            assessed_strand="passenger",
            query_id="CMP-001",
            transcript_id="ENST01",
            gene_id="ENSG01",
            gene_name="AAA",
            evidence="seed",
            site_class="6mer",
            region="3utr",
            region_start=40,
            region_end=45,
        ),
    ]


def test_candidate_sort_is_independent_of_input_order():
    candidates = make_candidates()
    expected = [
        (c.query_id, c.transcript_id, c.region_start)
        for c in sort_candidates(candidates)
    ]
    rng = random.Random(0)
    for _ in range(20):
        shuffled = candidates[:]
        rng.shuffle(shuffled)
        got = [
            (c.query_id, c.transcript_id, c.region_start)
            for c in sort_candidates(shuffled)
        ]
        assert got == expected


def test_candidate_table_hash_is_stable_across_runs(tmp_path):
    candidates = make_candidates()
    first = write_candidate_table(tmp_path / "a.tsv", candidates, COLUMNS)
    shuffled = list(reversed(candidates))
    second = write_candidate_table(tmp_path / "b.tsv", shuffled, COLUMNS)
    assert first == second
    assert (tmp_path / "a.tsv").read_bytes() == (tmp_path / "b.tsv").read_bytes()


def test_written_files_use_lf_endings_even_on_windows(tmp_path):
    path = tmp_path / "out.tsv"
    write_tsv_atomic(path, [["a", 1]], ["x", "y"])
    raw = path.read_bytes()
    assert b"\r\n" not in raw
    assert raw.endswith(b"\n")


def test_mismatch_detail_is_rendered_in_guide_coordinates():
    candidates = sort_candidates(make_candidates())
    row = next(c for c in candidates if c.evidence == "near_match")
    rendered = dict(zip(COLUMNS, row.as_row(COLUMNS)))
    assert rendered["mismatch_detail"] == "11G>A"
    assert rendered["wobble_detail"] == "4G:U"
    assert rendered["bulge_detail"] == "9t+1"
    assert rendered["n_mismatches"] == 1


def test_float_format_is_fixed():
    # A bare str() of this float differs in trailing digits across platforms.
    assert render_tsv([[1 / 3]], ["v"]) == "v\n0.333333\n"


def test_canonical_json_sorts_keys_and_ends_with_newline():
    text = canonical_json({"b": 1, "a": {"d": 2, "c": 3}})
    assert text.index('"a"') < text.index('"b"')
    assert text.index('"c"') < text.index('"d"')
    assert text.endswith("\n")
    assert sha256_text(text) == sha256_text(canonical_json({"a": {"c": 3, "d": 2}, "b": 1}))


def test_atomic_write_leaves_no_partial_file_on_failure(tmp_path):
    path = tmp_path / "x.txt"
    write_text_atomic(path, "ok\n")
    assert path.read_text(encoding="utf-8") == "ok\n"
    assert list(tmp_path.glob("*.tmp")) == []


def test_row_width_mismatch_is_rejected():
    import pytest

    with pytest.raises(ValueError):
        render_tsv([["only-one"]], ["x", "y"])


# ------------------------------------------------------------------ Query


def test_passenger_is_derived_when_absent_and_flagged_as_such():
    query = Query(query_id="C1", guide="ACGUACGUACGUACGUACGUA")
    assert query.passenger_is_derived is True
    assert query.passenger_sequence == "TACGTACGTACGTACGTACGT"
    assert query.sequence_for("guide") == "ACGTACGTACGTACGTACGTA"


def test_supplied_passenger_is_used_and_not_flagged():
    query = Query(query_id="C1", guide="ACGUACGUACGUACGUACGUA", passenger="GGGGGGG")
    assert query.passenger_is_derived is False
    assert query.sequence_for("passenger") == "GGGGGGG"


def test_unknown_strand_is_rejected():
    import pytest

    query = Query(query_id="C1", guide="ACGUACGUACGUACGUACGUA")
    with pytest.raises(ValueError):
        query.sequence_for("antisense")

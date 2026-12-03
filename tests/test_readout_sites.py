"""Seed enumeration over a named transcript subset (§3.2), used for dataset scoring.

The invariant these tests protect: **"enumerated, no sites" and "never enumerated" stay
different facts.** Collapsing them scores a transcript that had no 3' UTR to search as
a transcript that was searched and found clean, which is the quiet way a benchmark
flatters itself.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from sirna_ot.enumerate.readout_sites import (
    ReadoutSiteError,
    enumerate_readout_sites,
    load_utr_fasta,
)

GUIDE = "TTATAGAGCAAGAACACTGTTTT"
# Motifs for GUIDE, cross-checked against SeedMatchR 2.0.0 in tests/test_labels.py.
UTR_8MER = "AAGGCACCTCTATAAGTTCCGGTT"
UTR_7MER_M8 = "GGTTACCTCTATAGCCATTGAAC"
UTR_7MER_A1 = "TTGCAGATCTATAACCGGTTAAG"
UTR_NONE = "GGGCCCAAATTTGGGCCCAAATTTG"


@pytest.fixture
def utrs() -> dict[str, str]:
    return {
        "NM_8MER.1": UTR_8MER,
        "NM_7M8.1": UTR_7MER_M8,
        "NM_7A1.1": UTR_7MER_A1,
        "NM_NONE.1": UTR_NONE,
    }


def test_each_site_is_counted_once_under_its_most_specific_class(utrs):
    """One core occurrence is one site, not a nested 8mer/7mer/6mer tally.

    An 8mer site contains a 6mer core, but counting it under both would double-count a
    single binding event and inflate the POTS weighted sum -- POTS weights are per
    *site*, and an 8mer is already weighted 14.6 against the 6mer's 3.6.
    """
    sites = enumerate_readout_sites([GUIDE], utrs)
    assert sites.counts[GUIDE]["NM_8MER.1"] == {"8mer": 1}
    assert sites.counts[GUIDE]["NM_7M8.1"] == {"7mer-m8": 1}
    assert sites.counts[GUIDE]["NM_7A1.1"] == {"7mer-A1": 1}
    # A transcript with no site is absent from counts, not stored as an empty dict.
    assert "NM_NONE.1" not in sites.counts[GUIDE]


def test_an_enumerated_pair_with_no_sites_returns_explicit_zeros(utrs):
    """§4.2: POTS must distinguish "no sites of this class" from "not assessed"."""
    sites = enumerate_readout_sites([GUIDE], utrs)
    counts = sites.for_pair(GUIDE, "NM_NONE.1")
    assert counts == {"8mer": 0, "7mer-m8": 0, "7mer-A1": 0, "6mer": 0}


def test_a_transcript_never_enumerated_returns_none_not_zeros(utrs):
    """The distinction this module exists to preserve."""
    sites = enumerate_readout_sites([GUIDE], utrs)
    assert sites.for_pair(GUIDE, "NM_NOT_SEARCHED.9") is None


def test_transcripts_without_a_utr_are_reported_not_scored_as_clean(utrs):
    """8 of DeepRNAi's 9,189 readouts have a CDS running to the transcript end."""
    requested = [*utrs, "NM_NOUTR.1"]
    sites = enumerate_readout_sites([GUIDE], {**utrs, "NM_NOUTR.1": ""}, transcripts=requested)
    assert sites.missing_transcripts == ("NM_NOUTR.1",)
    assert "NM_NOUTR.1" not in sites.transcripts
    assert sites.for_pair(GUIDE, "NM_NOUTR.1") is None


def test_restricting_to_a_subset_searches_only_that_subset(utrs):
    sites = enumerate_readout_sites([GUIDE], utrs, transcripts=["NM_8MER.1", "NM_NONE.1"])
    assert sites.transcripts == ("NM_8MER.1", "NM_NONE.1")
    assert sites.describe()["pairs_enumerated"] == 2


def test_guides_are_normalised_and_deduplicated(utrs):
    sites = enumerate_readout_sites([GUIDE.lower(), GUIDE, f" {GUIDE} "], utrs)
    assert sites.guides == (GUIDE,)


def test_empty_inputs_fail_loudly(utrs):
    with pytest.raises(ReadoutSiteError, match="no guides"):
        enumerate_readout_sites([], utrs)
    with pytest.raises(ReadoutSiteError, match="no transcript"):
        enumerate_readout_sites([GUIDE], {}, transcripts=["NM_X.1"])


def test_describe_reports_what_was_searched(utrs):
    sites = enumerate_readout_sites([GUIDE], utrs)
    described = sites.describe()
    assert described["guides"] == 1
    assert described["transcripts"] == 4
    assert described["pairs_enumerated"] == 4
    assert described["pairs_with_at_least_one_site"] == 3
    assert "ours" in described["provenance"]


# ---------------------------------------------------------------------------
# FASTA loading
# ---------------------------------------------------------------------------


def test_utr_fasta_is_keyed_on_the_versioned_accession(tmp_path: Path):
    """DeepRNAi's readouts are versioned; stripping the version would widen the match."""
    path = tmp_path / "three_prime_utr.fa"
    path.write_text(
        ">NM_000014.6|2|A2M|3utr|4496-4669\nACGTACGT\nACGT\n"
        ">NM_000015.3|8|NAT2|3utr|1-10\nTTTTTTTTTT\n",
        encoding="utf-8",
        newline="\n",
    )
    utrs = load_utr_fasta(path)
    assert set(utrs) == {"NM_000014.6", "NM_000015.3"}
    # Wrapped lines are joined, not truncated at the first one.
    assert utrs["NM_000014.6"] == "ACGTACGTACGT"


def test_missing_utr_fasta_says_how_to_make_one(tmp_path: Path):
    with pytest.raises(ReadoutSiteError, match="sirna-ot extract"):
        load_utr_fasta(tmp_path / "absent.fa")

"""Thermodynamics, validated against siSPOTR's own 16,384-row SPS table.

The fixture is **not committed**. siSPOTR is GPL-licensed and its precomputed table is
a repo artefact; per third_party/LICENCES.md we may use it to validate an independent
reimplementation but must not ship it. So the table is located by path and these tests
skip with an explanation when it is absent.

Point at a copy with:

    SIRNA_OT_SPS_TABLE=/path/to/seedsps-20120813.tab
"""

from __future__ import annotations

import os
from pathlib import Path

import pytest

from sirna_ot.nucleic import reverse_complement
from sirna_ot.thermo import (
    NN_PARAMS,
    ThermoError,
    duplex_thermo,
    is_reverse_complement_symmetric,
    seed_pairing_stability,
)

# Default location: the sispotr-project clone sitting beside this repo.
_DEFAULT_SPS = (
    Path(__file__).resolve().parents[2]
    / "sispotr-project"
    / "base"
    / "src"
    / "main"
    / "resources"
    / "seedsps-20120813.tab"
)


def _sps_table_path() -> Path | None:
    override = os.environ.get("SIRNA_OT_SPS_TABLE")
    candidate = Path(override) if override else _DEFAULT_SPS
    return candidate if candidate.is_file() else None


@pytest.fixture(scope="module")
def sps_table() -> dict[str, float]:
    path = _sps_table_path()
    if path is None:
        pytest.skip(
            "siSPOTR SPS table not found (deliberately not committed -- GPL repo "
            f"artefact). Expected at {_DEFAULT_SPS} or $SIRNA_OT_SPS_TABLE."
        )
    table: dict[str, float] = {}
    with path.open(encoding="utf-8") as handle:
        header = next(handle)
        assert header.lower().startswith("seed"), f"unexpected header: {header!r}"
        for line in handle:
            if not line.strip():
                continue
            key, value = line.rstrip("\n").split("\t")
            table[key] = float(value)
    return table


# --------------------------------------------------------------------------- #
# Hand-worked cases. These need no fixture: they follow from the published
# parameters by arithmetic, so they fail loudly if a constant is ever mistyped.
# --------------------------------------------------------------------------- #


def test_least_stable_seven_mer_by_hand():
    # 4.09 + 6*(-0.93) + 2*0.45
    assert seed_pairing_stability("AAAAAAA") == pytest.approx(-0.59, abs=5e-3)


def test_most_stable_seven_mer_by_hand():
    # 4.09 + 5*(-3.26) + (-3.42), no terminal AU penalty (G...C ends)
    assert seed_pairing_stability("GGGGGGC") == pytest.approx(-15.63, abs=5e-3)


def test_terminal_au_penalty_is_applied_per_end():
    # GC has no AU end; AC has one; AT has two. Each end costs +0.45.
    both = duplex_thermo("AA").dG37  # 4.09 - 0.93 + 2*0.45
    assert both == pytest.approx(4.06, abs=5e-3)
    none = duplex_thermo("GC").dG37  # 4.09 - 3.42
    assert none == pytest.approx(0.67, abs=5e-3)


def test_u_is_normalised_to_t():
    assert seed_pairing_stability("AAAAAAA") == seed_pairing_stability("aaaaaaa")
    assert seed_pairing_stability("UUUUUUU") == seed_pairing_stability("TTTTTTT")


def test_too_short_to_be_a_duplex():
    with pytest.raises(ThermoError, match="at least 2"):
        duplex_thermo("A")


def test_n_is_rejected_rather_than_silently_scored():
    # An ambiguous base has no stacking parameter. Scoring it as if it did would put a
    # fabricated number in a regulatory artefact.
    with pytest.raises(ValueError):
        duplex_thermo("AANAAAA")


# --------------------------------------------------------------------------- #
# Structural invariants of the parameter table itself.
# --------------------------------------------------------------------------- #


def test_all_sixteen_steps_are_parameterised():
    expected = {a + b for a in "ACGT" for b in "ACGT"}
    assert set(NN_PARAMS) == expected


def test_each_step_matches_its_reverse_complement():
    # Ten independent stacks written out as sixteen. If a transcription slip broke the
    # symmetry, dG37 would silently depend on which strand you read.
    for step, values in NN_PARAMS.items():
        assert NN_PARAMS[reverse_complement(step)] == values, step


def test_published_dg_is_consistent_with_dh_and_ds():
    # dG37 = dH - T*dS. The table carries all three independently, so this catches a
    # typo in any one of them. Published values are rounded, hence the loose tolerance.
    for step, (dH, dS, dG) in NN_PARAMS.items():
        assert dH - 310.15 * dS / 1000.0 == pytest.approx(dG, abs=0.02), step


# --------------------------------------------------------------------------- #
# The real validation: every one of the 16,384 seven-mers.
# --------------------------------------------------------------------------- #


def test_sps_table_is_complete(sps_table):
    assert len(sps_table) == 16384, "expected all 4^7 seven-mers"


def test_reproduces_every_published_sps_value(sps_table):
    """Exact agreement at the table's two decimal places, all 16,384 rows."""
    worst_key, worst_error = None, 0.0
    mismatches = []
    for key, published in sps_table.items():
        computed = seed_pairing_stability(key)
        error = abs(computed - published)
        if error > worst_error:
            worst_key, worst_error = key, error
        if round(computed, 2) != published:
            mismatches.append((key, published, computed))
    assert not mismatches[:10], f"{len(mismatches)} rows disagree; first: {mismatches[:10]}"
    # Published to 2 dp, so anything above half an ulp of that is a real disagreement.
    assert worst_error < 5e-3, f"worst row {worst_key}: {worst_error}"


def test_sps_extremes_match_the_published_table(sps_table):
    least = max(sps_table.items(), key=lambda kv: kv[1])
    most = min(sps_table.items(), key=lambda kv: kv[1])
    assert least == ("AAAAAAA", -0.59)
    assert most == ("GGGGGGC", -15.63)


def test_reverse_complement_symmetry_holds_across_the_table(sps_table):
    """SPS(k) == SPS(revcomp(k)) -- a property of nearest-neighbour thermodynamics.

    This is why SPS is orientation-free while POTS is not: the POTS *counts* are
    strand-specific, the SPS column is not. Confusing the two is the orientation trap
    documented in docs/pots_validation_spec.md.
    """
    for key in sps_table:
        assert is_reverse_complement_symmetric(key), key


# --------------------------------------------------------------------------- #
# Melting temperature.
# --------------------------------------------------------------------------- #


def test_melting_temperature_rises_with_duplex_stability():
    weak = duplex_thermo("AAAAAAA").melting_temperature(1e-6)
    strong = duplex_thermo("GGGGGGC").melting_temperature(1e-6)
    assert strong > weak


def test_melting_temperature_rises_with_concentration():
    duplex = duplex_thermo("TGGGTCT")
    assert duplex.melting_temperature(1e-5) > duplex.melting_temperature(1e-7)


def test_melting_temperature_rejects_nonsense_concentration():
    duplex = duplex_thermo("TGGGTCT")
    with pytest.raises(ThermoError, match="positive"):
        duplex.melting_temperature(0.0)

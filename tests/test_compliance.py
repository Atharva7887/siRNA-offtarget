"""Licence clearance enforced in code (§5.1).

The research-phase policy permits research-only components now. The failure it creates
is organisational, not legal: "we used ViennaRNA for research" becoming "we shipped
ViennaRNA". These tests are that failure, written down.
"""

from __future__ import annotations

import pytest

from sirna_ot.compliance import (
    clearance,
    RESEARCH_ONLY,
    ClearanceError,
    assert_phase_allows,
    known_components,
    require_component,
    results_disclaimer,
    validate_declared,
)
from sirna_ot.config import load_config


def _client_config(**compliance):
    """mode_client with its bucket filled, so storage validation passes."""
    overrides = {
        "storage": {
            "backend": "s3",
            "bucket": "example-client-bucket",
            "region": "eu-west-1",
        }
    }
    if compliance:
        overrides["compliance"] = compliance
    return load_config("client", overrides=overrides)


# --------------------------------------------------------------------------- #
# The registry
# --------------------------------------------------------------------------- #


def test_every_component_names_a_clean_alternative():
    """Naming it here is what makes the swap a decision taken, not one deferred."""
    for name, component in RESEARCH_ONLY.items():
        assert component.clean_alternative.strip(), name
        assert component.why_restricted.strip(), name
        assert component.name == name


def test_viennarna_is_registered():
    assert "viennarna" in known_components()


def test_unknown_component_is_rejected_not_ignored():
    """A typo must not silently disable the guard."""
    with pytest.raises(ClearanceError, match="unknown research-only component"):
        validate_declared(["viennrna"])


def test_declarations_are_normalised():
    assert validate_declared([" ViennaRNA "]) == ["viennarna"]


def test_duplicate_declarations_are_rejected():
    with pytest.raises(ClearanceError, match="more than once"):
        validate_declared(["viennarna", "viennarna"])


def test_unrestricted_components_are_not_policed():
    """bowtie2 is GPL -- distribution-triggered, not use-restricted. No gate needed."""
    config = load_config("public")
    require_component(config, "bowtie2")  # must not raise
    require_component(config, "eternafold")


# --------------------------------------------------------------------------- #
# Gate 1 — declaration
# --------------------------------------------------------------------------- #


def test_deliverable_phase_refuses_a_research_only_component():
    with pytest.raises(ClearanceError, match="DELIVERABLE"):
        assert_phase_allows("deliverable", ["viennarna"])


def test_deliverable_phase_with_nothing_declared_is_fine():
    assert_phase_allows("deliverable", [])


def test_research_phase_permits_declaration():
    assert_phase_allows("research", ["viennarna", "nupack"])


def test_the_refusal_names_the_replacement():
    """An error that only says no costs a round trip to the register."""
    with pytest.raises(ClearanceError) as caught:
        assert_phase_allows("deliverable", ["viennarna"])
    assert "EternaFold" in str(caught.value)


# --------------------------------------------------------------------------- #
# Gate 2 — use
# --------------------------------------------------------------------------- #


def test_using_an_undeclared_component_is_refused():
    """Gate 1 alone is bypassed by simply not declaring. This is why Gate 2 exists."""
    config = load_config("public")
    assert config.compliance.research_only_enabled == []
    with pytest.raises(ClearanceError, match="was not declared"):
        require_component(config, "viennarna")


def test_declaring_then_using_is_allowed_in_research():
    config = load_config(
        "public", overrides={"compliance": {"research_only_enabled": ["viennarna"]}}
    )
    require_component(config, "viennarna")  # must not raise


def test_declaring_one_does_not_permit_another():
    config = load_config(
        "public", overrides={"compliance": {"research_only_enabled": ["viennarna"]}}
    )
    require_component(config, "viennarna")
    with pytest.raises(ClearanceError, match="was not declared"):
        require_component(config, "nupack")


def test_a_config_without_a_compliance_block_cannot_authorise_use():
    class Bare:
        pass

    with pytest.raises(ClearanceError, match="no compliance block"):
        require_component(Bare(), "viennarna")


# --------------------------------------------------------------------------- #
# Mode B — the case that actually matters
# --------------------------------------------------------------------------- #


def test_client_mode_is_pinned_to_deliverable():
    assert _client_config().compliance.phase == "deliverable"


def test_client_mode_refuses_a_research_only_component():
    """The headline guarantee: a research-only component cannot reach client data."""
    with pytest.raises(ClearanceError, match="DELIVERABLE"):
        _client_config(research_only_enabled=["viennarna"])


def test_client_mode_refuses_use_even_if_the_phase_is_overridden_to_research():
    """Defence in depth is the point, but an explicit override is still visible.

    Overriding the phase back to research in client mode is possible -- config is not a
    security boundary -- but it is an explicit, reviewable act, and Gate 2 still demands
    the component be declared.
    """
    config = _client_config(phase="research")
    with pytest.raises(ClearanceError, match="was not declared"):
        require_component(config, "viennarna")


def test_public_mode_defaults_to_research_with_nothing_enabled():
    config = load_config("public")
    assert config.compliance.phase == "research"
    assert config.compliance.research_only_enabled == []


def test_a_typo_in_the_compliance_block_fails_loudly():
    # extra="forbid" -- a misspelled key must not be silently ignored.
    with pytest.raises(ValueError):
        load_config("public", overrides={"compliance": {"phaze": "research"}})


def test_an_invalid_phase_is_rejected():
    with pytest.raises(ValueError):
        load_config("public", overrides={"compliance": {"phase": "production"}})


# --------------------------------------------------------------------------- #
# Provenance
# --------------------------------------------------------------------------- #


def test_a_clean_run_carries_no_disclaimer():
    assert results_disclaimer([]) is None


def test_a_research_only_run_says_so():
    text = results_disclaimer(["viennarna"])
    assert "viennarna" in text
    assert "re-derived" in text


def test_the_disclaimer_is_stable_regardless_of_order():
    assert results_disclaimer(["nupack", "viennarna"]) == results_disclaimer(
        ["viennarna", "nupack"]
    )


# --------------------------------------------------------------------------- #
# Clearance report — "the commercial line is clean" as a provable statement
# --------------------------------------------------------------------------- #


def test_a_clean_config_is_deliverable_safe():
    report = clearance(load_config("public"))
    assert report.deliverable_safe
    assert report.blockers == ()
    assert report.disclaimer is None
    assert "DELIVERABLE-SAFE" in report.render()


def test_client_mode_is_deliverable_safe():
    """The guarantee that replaces a separate commercial branch.

    A branch is a convention a test cannot check. This is a property of the shipped
    configuration, asserted every time the suite runs.
    """
    report = clearance(_client_config())
    assert report.deliverable_safe
    assert report.phase == "deliverable"


def test_enabling_a_research_component_makes_it_unsafe_and_says_why():
    config = load_config(
        "public", overrides={"compliance": {"research_only_enabled": ["viennarna"]}}
    )
    report = clearance(config)
    assert not report.deliverable_safe
    assert any("EternaFold" in blocker for blocker in report.blockers)
    assert report.disclaimer and "re-derived" in report.disclaimer


def test_the_report_warns_that_model_weights_carry_the_contamination():
    """The failure a branch would NOT catch.

    Separating source does not separate artefacts: weights fitted on features computed
    by a research-only tool are themselves derived from it.
    """
    config = load_config(
        "public", overrides={"compliance": {"research_only_enabled": ["viennarna"]}}
    )
    assert "model weights" in clearance(config).render()


def test_clearance_is_json_serialisable():
    import json

    payload = clearance(load_config("public")).to_dict()
    assert json.loads(json.dumps(payload))["deliverable_safe"] is True


def test_a_config_without_compliance_is_not_assumed_safe():
    class Bare:
        mode = "improvised"

    report = clearance(Bare())
    assert not report.deliverable_safe

"""Baselines wired through config, and the split discipline around them."""

from __future__ import annotations

import json

import pytest

from sirna_ot.baselines.base import Instance
from sirna_ot.baselines.batch_only import ControlLeakError
from sirna_ot.baselines.build import (
    build_sequence_baselines,
    pots_weights,
    run_baseline_comparison,
    sidirect_config,
)
from sirna_ot.canonical import canonical_json
from sirna_ot.config import load_config

GUIDE_A = "ATACGCGCGCATCTGACTGTA"
GUIDE_B = "ATTTTTTTGCATCTGACTGTA"


@pytest.fixture(scope="module")
def config():
    return load_config("public")


def _instances(compounds, guide_by_compound, batches=("b1", "b2")):
    instances, labels = [], []
    for compound in compounds:
        for batch in batches:
            for index in range(4):
                instances.append(
                    Instance(
                        compound_id=compound,
                        transcript_id=f"{compound}-{batch}-{index}",
                        guide=guide_by_compound[compound],
                        site_counts={"8mer": index, "6mer": 2 * index},
                        mismatch_positions=(3, 11) if index % 2 else None,
                        context={
                            "experiment": "E1",
                            "batch": batch,
                            "cell_system": "HeLa",
                            "dose_band": "low",
                            "timepoint": "24h",
                            "platform": "rnaseq",
                        },
                    )
                )
                labels.append(1 if (index + (batch == "b1")) % 2 else 0)
    return instances, labels


# --------------------------------------------------------------------------- #
# Config plumbing
# --------------------------------------------------------------------------- #


def test_config_carries_the_threshold_rather_than_the_code(config):
    assert config.baselines.sidirect.tm_threshold_c == 21.5
    assert config.baselines.sidirect.tm_threshold_provenance == "published_freier_1986"


def test_sidirect_config_round_trips(config):
    built = sidirect_config(config)
    assert built.specificity_window == (2, 20)
    assert built.min_mismatches == 2
    assert built.strand_concentration == pytest.approx(1e-6)


def test_pots_weights_come_from_config_with_provenance(config):
    weights = pots_weights(config)
    assert weights.weights["8mer"] == pytest.approx(14.6)
    assert "published" in weights.provenance


def test_overriding_a_weight_changes_the_score(config):
    overridden = load_config(
        "public", overrides={"baselines": {"sispotr": {
            "weights": {"8mer": 99.0, "7mer-m8": 1.0, "7mer-A1": 1.0, "6mer": 1.0},
            "weights_provenance": "test refit",
        }}}
    )
    assert pots_weights(overridden).weights["8mer"] == pytest.approx(99.0)


def test_config_rejects_a_compound_describing_control_feature():
    with pytest.raises((ControlLeakError, ValueError)):
        load_config(
            "public",
            overrides={"baselines": {"batch_only": {"features": ["batch", "seed_tm"]}}},
        )


def test_config_rejects_nonsense_recall_targets():
    with pytest.raises(ValueError, match="recall targets"):
        load_config("public", overrides={"baselines": {"recall_targets": [1.4]}})


def test_config_rejects_a_typo_in_the_baselines_block():
    # extra="forbid": a misspelled threshold must fail loudly, not be ignored.
    with pytest.raises(ValueError):
        load_config(
            "public", overrides={"baselines": {"sidirect": {"tm_threshhold_c": 20.0}}}
        )


def test_config_rejects_negative_weights():
    with pytest.raises(ValueError, match="non-negative"):
        load_config(
            "public",
            overrides={"baselines": {"sispotr": {"weights": {"8mer": -1.0}}}},
        )


def test_three_sequence_baselines_are_built(config):
    names = [scorer.name for scorer in build_sequence_baselines(config)]
    assert names == ["sidirect_seed_tm", "sidirect_full", "sispotr_pots"]


# --------------------------------------------------------------------------- #
# End-to-end comparison -- §4's acceptance criterion
# --------------------------------------------------------------------------- #


def test_full_comparison_runs_end_to_end(config):
    train, train_labels = _instances(["c1", "c2"], {"c1": GUIDE_A, "c2": GUIDE_B})
    test, test_labels = _instances(["c3", "c4"], {"c3": GUIDE_A, "c4": GUIDE_B})

    report = run_baseline_comparison(
        config, train, train_labels, test, test_labels, split="holdout-compound"
    )

    assert set(report["metrics"]) == {
        "sidirect_seed_tm",
        "sidirect_full",
        "sispotr_pots",
        "batch_only_control",
    }
    assert report["n_test_groups"] == 2
    for metrics in report["metrics"].values():
        assert metrics["n"] == len(test)
        assert metrics["split"] == "holdout-compound"
        assert set(metrics["retention_at_recall"]) == {"0.90", "0.95", "0.99"}
    # One verdict per non-control scorer.
    assert len(report["verdicts"]) == 3


def test_report_is_canonical_json_serialisable(config):
    train, train_labels = _instances(["c1", "c2"], {"c1": GUIDE_A, "c2": GUIDE_B})
    test, test_labels = _instances(["c3"], {"c3": GUIDE_A})
    report = run_baseline_comparison(
        config, train, train_labels, test, test_labels, split="holdout"
    )
    # Byte-identical output is a repo-wide property; the report must not break it.
    text = canonical_json(report)
    assert json.loads(text)["split"] == "holdout"
    assert text.endswith("\n")
    assert "\r" not in text


def test_the_published_caveat_reaches_the_report(config):
    train, train_labels = _instances(["c1", "c2"], {"c1": GUIDE_A, "c2": GUIDE_B})
    test, test_labels = _instances(["c3"], {"c3": GUIDE_A})
    report = run_baseline_comparison(
        config, train, train_labels, test, test_labels, split="holdout"
    )
    caveats = report["scorers"]["sidirect_seed_tm"]["caveats"]
    assert caveats and "re-derived" in caveats[0]


def test_a_compound_on_both_sides_of_the_split_is_refused(config):
    """Principle 1, enforced rather than documented."""
    train, train_labels = _instances(["c1", "c2"], {"c1": GUIDE_A, "c2": GUIDE_B})
    test, test_labels = _instances(["c2"], {"c2": GUIDE_B})
    with pytest.raises(ValueError, match="row-level split"):
        run_baseline_comparison(
            config, train, train_labels, test, test_labels, split="leaky"
        )

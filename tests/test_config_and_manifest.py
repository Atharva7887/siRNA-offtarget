"""Config layering and manifest identity tests (§1.4, §3.1)."""

from __future__ import annotations

import json

import pytest
from pydantic import ValidationError

from sirna_ot.config import SpeciesRef, deep_merge, load_config
from sirna_ot.refdata.manifest import Manifest, ManifestEntry
from sirna_ot.refdata.sources import file_by_role, resolve_files


# ------------------------------------------------------------------ config


def test_deep_merge_overrides_leaves_not_whole_branches():
    base = {"a": {"x": 1, "y": 2}, "b": 3}
    merged = deep_merge(base, {"a": {"y": 99}})
    assert merged == {"a": {"x": 1, "y": 99}, "b": 3}
    assert base == {"a": {"x": 1, "y": 2}, "b": 3}  # input untouched


def test_public_mode_loads_and_pins_every_species():
    config = load_config("public")
    assert config.mode == "public"
    for name, ref in config.refdata.species.items():
        assert ref.release and ref.release.lower() not in {"latest", "current"}
        assert ref.assembly


def test_release_latest_is_rejected():
    # §3.1: the release must be pinned, never "latest".
    with pytest.raises(ValidationError):
        SpeciesRef(source="gencode", lineage="human", release="latest", assembly="GRCh38")


def test_gencode_species_requires_a_lineage():
    with pytest.raises(ValidationError):
        SpeciesRef(source="gencode", release="50", assembly="GRCh38")


def test_ensembl_species_requires_a_species_name():
    with pytest.raises(ValidationError):
        SpeciesRef(source="ensembl", release="116", assembly="GRCr8")


def test_unknown_config_key_is_rejected_not_ignored():
    with pytest.raises(ValidationError):
        SpeciesRef(
            source="gencode",
            lineage="human",
            release="50",
            assembly="GRCh38",
            typo_field=1,
        )


def test_client_mode_without_a_bucket_fails_loudly():
    # Mode B must never silently write client artefacts to a local disk.
    with pytest.raises(ValidationError):
        load_config("client")


def test_unknown_species_raises_with_a_helpful_message():
    config = load_config("public")
    with pytest.raises(KeyError) as excinfo:
        config.species("llama")
    assert "configured species are" in str(excinfo.value)


def test_thresholds_live_in_config_not_in_code():
    """§10 anti-pattern: hardcoding a reference build or a threshold."""
    config = load_config("public")
    assert config.enumeration.seed.start == 2
    assert config.enumeration.seed.end == 8
    assert config.enumeration.near_match.max_mismatches >= 2


# ------------------------------------------------------------------ sources


def test_gencode_urls_are_built_for_human_and_mouse():
    config = load_config("public")
    _, human = config.species("human")
    urls = {f.role: f.url for f in resolve_files(human)}
    assert urls["transcripts"].endswith(f"gencode.v{human.release}.transcripts.fa.gz")
    assert "Gencode_human" in urls["transcripts"]
    assert "pc_transcripts" in urls


def test_ensembl_urls_are_built_for_tox_species():
    config = load_config("public")
    _, rat = config.species("rat")
    ref_file = file_by_role(rat, "transcripts")
    assert ref_file.filename == f"Rattus_norvegicus.{rat.assembly}.cdna.all.fa.gz"
    assert f"release-{rat.release}" in ref_file.url


def test_species_schema_is_parameterised_not_human_only():
    """§3.1: rat and cynomolgus must work from day one, not be retrofitted."""
    config = load_config("public")
    for name in ("human", "mouse", "rat", "cynomolgus"):
        _, ref = config.species(name)
        assert file_by_role(ref, "transcripts").url.startswith("https://")


def test_missing_role_raises():
    config = load_config("public")
    _, rat = config.species("rat")
    with pytest.raises(KeyError):
        file_by_role(rat, "pc_transcripts")  # Ensembl has no UTR-annotated FASTA


# ------------------------------------------------------------------ manifest


def entry(**overrides) -> ManifestEntry:
    base = dict(
        species="human",
        source="gencode",
        release="50",
        assembly="GRCh38",
        role="transcripts",
        filename="gencode.v50.transcripts.fa.gz",
        url="https://example.invalid/gencode.v50.transcripts.fa.gz",
        sha256="a" * 64,
        size_bytes=123,
        retrieved_utc="2026-12-02T00:00:00Z",
    )
    base.update(overrides)
    return ManifestEntry(**base)


def test_content_hash_ignores_retrieval_time_and_url():
    """Re-downloading the same release must not invalidate downstream artefacts."""
    a = Manifest.build([entry()])
    b = Manifest.build(
        [entry(retrieved_utc="2027-05-05T12:00:00Z", url="https://mirror.invalid/x.gz")]
    )
    assert a.content_hash == b.content_hash


def test_content_hash_changes_when_the_data_changes():
    a = Manifest.build([entry()])
    assert Manifest.build([entry(sha256="b" * 64)]).content_hash != a.content_hash
    assert Manifest.build([entry(release="49")]).content_hash != a.content_hash
    assert Manifest.build([entry(assembly="GRCh37")]).content_hash != a.content_hash


def test_entry_order_does_not_affect_the_hash():
    one = entry()
    two = entry(role="pc_transcripts", filename="pc.fa.gz", sha256="c" * 64)
    assert Manifest.build([one, two]).content_hash == Manifest.build([two, one]).content_hash


def test_duplicate_species_role_is_rejected():
    with pytest.raises(ValueError):
        Manifest.build([entry(), entry(sha256="d" * 64)])


def test_with_entry_replaces_the_same_species_role():
    manifest = Manifest.build([entry()]).with_entry(entry(sha256="e" * 64))
    assert len(manifest.entries) == 1
    assert manifest.get("human", "transcripts").sha256 == "e" * 64


def test_round_trip_through_json():
    manifest = Manifest.build([entry()])
    restored = Manifest.from_json(manifest.to_json())
    assert restored == manifest
    assert restored.content_hash == manifest.content_hash


def test_tampered_manifest_is_detected():
    manifest = Manifest.build([entry()])
    data = json.loads(manifest.to_json())
    data["entries"][0]["sha256"] = "f" * 64  # edit the file by hand
    with pytest.raises(ValueError, match="content_hash does not match"):
        Manifest.from_json(json.dumps(data))


def test_missing_entry_message_tells_you_what_to_do():
    with pytest.raises(KeyError, match="Fetch the reference"):
        Manifest().get("human", "transcripts")


def test_read_of_absent_manifest_is_empty_not_an_error(tmp_path):
    assert Manifest.read(tmp_path / "nope.json").entries == ()

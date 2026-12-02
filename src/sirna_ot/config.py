"""Layered configuration loading.

``default.yaml`` carries every setting; a mode file (``mode_public.yaml`` /
``mode_client.yaml``) deep-merges on top. Switching Mode A -> Mode B must be a config
change only (§0).
"""

from __future__ import annotations

import copy
from pathlib import Path
from typing import Any, Literal

import yaml
from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator

REPO_ROOT = Path(__file__).resolve().parents[2]
CONFIG_DIR = REPO_ROOT / "config"


class _Base(BaseModel):
    # Reject unknown keys: a typo in a YAML threshold must fail loudly, not be ignored.
    model_config = ConfigDict(extra="forbid")


class DeterminismConfig(_Base):
    seed: int = 1734
    float_format: str = "%.6g"
    newline: str = "\n"


class PathsConfig(_Base):
    data_dir: Path = Path("data")
    cache_dir: Path = Path("data/cache")
    index_dir: Path = Path("data/index")
    reports_dir: Path = Path("reports")

    def resolved(self, root: Path) -> "PathsConfig":
        """Make every path absolute against the repo root."""
        return PathsConfig(
            **{
                name: (root / value) if not value.is_absolute() else value
                for name, value in self.model_dump().items()
            }
        )


class SpeciesRef(_Base):
    source: Literal["gencode", "ensembl"]
    release: str
    assembly: str
    lineage: Literal["human", "mouse"] | None = None
    ensembl_species: str | None = None

    @field_validator("release")
    @classmethod
    def _no_latest(cls, value: str) -> str:
        # §3.1: "version pinned in config (do not use 'latest')".
        if value.strip().lower() in {"latest", "current", ""}:
            raise ValueError(
                "reference release must be an explicit pinned version, not 'latest'"
            )
        return value

    @model_validator(mode="after")
    def _source_fields(self) -> "SpeciesRef":
        if self.source == "gencode" and self.lineage is None:
            raise ValueError("gencode species require a 'lineage' (human|mouse)")
        if self.source == "ensembl" and not self.ensembl_species:
            raise ValueError("ensembl species require an 'ensembl_species' name")
        return self


class RefdataConfig(_Base):
    default_species: str = "human"
    # EBI throttles per connection rather than per client, so a few parallel byte
    # ranges are several times faster than one stream. Kept modest to stay a polite
    # client. Set to 1 to force a single serial stream.
    download_connections: int = 6
    species: dict[str, SpeciesRef]

    @model_validator(mode="after")
    def _default_exists(self) -> "RefdataConfig":
        if self.default_species not in self.species:
            raise ValueError(
                f"default_species {self.default_species!r} is not defined in refdata.species"
            )
        return self


class SeedConfig(_Base):
    start: int = 2
    end: int = 8

    @model_validator(mode="after")
    def _ordered(self) -> "SeedConfig":
        if self.start < 1 or self.end < self.start:
            raise ValueError("seed positions must satisfy 1 <= start <= end")
        return self

    @property
    def length(self) -> int:
        return self.end - self.start + 1


class Bowtie2Config(_Base):
    runner: Literal["docker", "wsl", "native"] = "docker"
    image: str = "quay.io/biocontainers/bowtie2"
    tag: str = "2.5.5--h63e9258_2"
    digest: str | None = None
    # Alignment threads. MUST stay 1: with >1, bowtie2 emits alignments in
    # completion order, so the SAM file differs run to run. We re-sort the candidate
    # table anyway, but a stable intermediate is worth more than the speed here.
    threads: int = 1
    # Index-build threads. Safe to raise: bowtie2-build's output index is determined
    # by the input sequence alone, not by how many threads assembled it. This is a
    # one-off cost of tens of minutes on a full transcriptome, so it is worth taking.
    build_threads: int = 8
    seed: int = 1734
    seed_length: int = 10
    seed_mismatches: int = 1
    seed_interval: str = "C,1,0"
    effort_D: int = 25
    effort_R: int = 4

    @property
    def reference(self) -> str:
        """Image reference, preferring the digest pin over the mutable tag."""
        if self.digest:
            return f"{self.image}@{self.digest}"
        return f"{self.image}:{self.tag}"


class NearMatchConfig(_Base):
    max_mismatches: int = 3
    # bowtie2 charges a G:U wobble as a mismatch, so the alignment score budget needs
    # headroom beyond max_mismatches or wobble-rich real off-targets are never reported.
    # This is a search-sensitivity knob, not a biological limit.
    wobble_budget: int = 2
    allow_bulges: bool = True
    max_bulges: int = 1
    max_bulge_length: int = 1
    assess_strands: list[Literal["guide", "passenger"]] = Field(
        default_factory=lambda: ["guide", "passenger"]
    )
    backend: Literal["bowtie2"] = "bowtie2"
    bowtie2: Bowtie2Config = Field(default_factory=Bowtie2Config)

    @model_validator(mode="after")
    def _strands(self) -> "NearMatchConfig":
        if not self.assess_strands:
            raise ValueError("at least one strand must be assessed")
        if len(set(self.assess_strands)) != len(self.assess_strands):
            raise ValueError("assess_strands contains duplicates")
        return self


class EnumerationConfig(_Base):
    seed: SeedConfig = Field(default_factory=SeedConfig)
    site_classes: list[str] = Field(
        default_factory=lambda: ["8mer", "7mer-m8", "7mer-A1", "6mer"]
    )
    near_match: NearMatchConfig = Field(default_factory=NearMatchConfig)


class OutputConfig(_Base):
    candidate_table_columns: list[str]


class StorageConfig(_Base):
    backend: Literal["local", "s3"] = "local"
    bucket: str = ""
    prefix: str = ""
    region: str = ""
    sse: str = ""
    kms_key_id: str = ""

    @model_validator(mode="after")
    def _s3_complete(self) -> "StorageConfig":
        # Mode B must fail loudly rather than silently writing client artefacts locally.
        if self.backend == "s3" and not self.bucket:
            raise ValueError(
                "storage.backend is 's3' but no bucket is configured. "
                "Fill in config/mode_client.yaml before running in client mode."
            )
        return self


class Config(_Base):
    schema_version: int
    mode: str
    determinism: DeterminismConfig = Field(default_factory=DeterminismConfig)
    paths: PathsConfig = Field(default_factory=PathsConfig)
    refdata: RefdataConfig
    enumeration: EnumerationConfig = Field(default_factory=EnumerationConfig)
    output: OutputConfig
    storage: StorageConfig = Field(default_factory=StorageConfig)

    def species(self, name: str | None = None) -> tuple[str, SpeciesRef]:
        key = name or self.refdata.default_species
        if key not in self.refdata.species:
            known = ", ".join(sorted(self.refdata.species))
            raise KeyError(f"unknown species {key!r}; configured species are: {known}")
        return key, self.refdata.species[key]


def deep_merge(base: dict[str, Any], override: dict[str, Any]) -> dict[str, Any]:
    """Recursively merge ``override`` into ``base``. Lists replace, they do not append."""
    result = copy.deepcopy(base)
    for key, value in override.items():
        if key in result and isinstance(result[key], dict) and isinstance(value, dict):
            result[key] = deep_merge(result[key], value)
        else:
            result[key] = copy.deepcopy(value)
    return result


def _read_yaml(path: Path) -> dict[str, Any]:
    with open(path, "r", encoding="utf-8") as handle:
        data = yaml.safe_load(handle) or {}
    if not isinstance(data, dict):
        raise ValueError(f"{path} must contain a YAML mapping at the top level")
    return data


def load_config(
    mode: str = "public",
    config_dir: Path | None = None,
    overrides: dict[str, Any] | None = None,
    resolve_paths: bool = True,
) -> Config:
    """Load ``default.yaml`` layered with ``mode_<mode>.yaml``."""
    config_dir = Path(config_dir) if config_dir else CONFIG_DIR
    default_path = config_dir / "default.yaml"
    if not default_path.exists():
        raise FileNotFoundError(f"missing base configuration: {default_path}")

    merged = _read_yaml(default_path)
    mode_path = config_dir / f"mode_{mode}.yaml"
    if mode_path.exists():
        merged = deep_merge(merged, _read_yaml(mode_path))
    elif mode != "default":
        raise FileNotFoundError(f"unknown mode {mode!r}: no such file {mode_path}")

    if overrides:
        merged = deep_merge(merged, overrides)

    config = Config.model_validate(merged)
    if resolve_paths:
        config = config.model_copy(
            update={"paths": config.paths.resolved(config_dir.parent)}
        )
    return config

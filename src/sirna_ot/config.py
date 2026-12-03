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
    source: Literal["gencode", "ensembl", "refseq"]
    release: str
    assembly: str
    lineage: Literal["human", "mouse"] | None = None
    ensembl_species: str | None = None
    #: RefSeq assembly accession, e.g. GCF_000001405.40. Part of the path *and* of the
    #: pin: the same annotation release number is published under several assembly
    #: accessions, so the release alone does not identify the files.
    refseq_accession: str | None = None
    #: RefSeq taxonomy id, e.g. 9606. Also part of the path.
    taxon_id: str | None = None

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
        if self.source == "refseq":
            missing = [
                name
                for name in ("refseq_accession", "taxon_id")
                if not getattr(self, name)
            ]
            if missing:
                raise ValueError(
                    f"refseq species require {missing}. The annotation release number "
                    "alone does not identify the files: the same release is published "
                    "under several assembly accessions."
                )
        return self


class RefdataConfig(_Base):
    default_species: str = "human"
    # EBI throttles per connection rather than per client, so a few parallel byte
    # ranges are several times faster than one stream. Kept modest to stay a polite
    # client. Set to 1 to force a single serial stream.
    download_connections: int = 4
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


class SiDirectBaselineConfig(_Base):
    """§4.1. The threshold is config, never a constant in code.

    The published 21.5 degC comes from Freier 1986 parameters; `thermo.py` uses
    Xia 1998, a different Tm scale, and Tm also moves with strand concentration. So the
    number must be re-derived. `tm_threshold_provenance` records whether that has
    happened; while it reads `published_freier_1986` the caveat travels into every
    metric object the rule produces.
    """

    seed_start: int = 2
    seed_end: int = 8
    #: Total strand concentration C_T, mol/L. Tm is meaningless without it.
    strand_concentration_m: float = 1e-6
    tm_threshold_c: float = 21.5
    tm_threshold_provenance: Literal["published_freier_1986", "rederived"] = (
        "published_freier_1986"
    )
    specificity_window: list[int] = Field(default_factory=lambda: [2, 20])
    min_mismatches: int = 2

    @model_validator(mode="after")
    def _window(self) -> "SiDirectBaselineConfig":
        if len(self.specificity_window) != 2:
            raise ValueError("specificity_window must be [start, end]")
        start, end = self.specificity_window
        if start < 1 or end < start:
            raise ValueError("specificity_window must satisfy 1 <= start <= end")
        if self.strand_concentration_m <= 0:
            raise ValueError("strand_concentration_m must be positive")
        return self


class SiSpotrBaselineConfig(_Base):
    """§4.2. Weights are refittable parameters, not constants."""

    weights: dict[str, float] = Field(
        default_factory=lambda: {
            "8mer": 14.6,
            "7mer-m8": 7.7,
            "7mer-A1": 6.6,
            "6mer": 3.6,
        }
    )
    weights_provenance: str = "published siSPOTR weights"

    @model_validator(mode="after")
    def _weights(self) -> "SiSpotrBaselineConfig":
        if not self.weights_provenance.strip():
            raise ValueError("weights_provenance must say where the weights came from")
        negative = {k: v for k, v in self.weights.items() if v < 0}
        if negative:
            raise ValueError(f"POTS weights must be non-negative, got {negative}")
        return self


class BatchOnlyBaselineConfig(_Base):
    """§4.3. Features describe the experiment, never the compound."""

    features: list[str] = Field(
        default_factory=lambda: [
            "experiment",
            "batch",
            "cell_system",
            "dose_band",
            "timepoint",
            "platform",
        ]
    )
    #: Refuse to fit when a context feature determines compound identity for more than
    #: this share of instances -- then it is a compound id under another name.
    leakage_tolerance: float = 0.5

    @model_validator(mode="after")
    def _features(self) -> "BatchOnlyBaselineConfig":
        if not self.features:
            raise ValueError("the batch-only control needs at least one feature")
        if not 0.0 < self.leakage_tolerance <= 1.0:
            raise ValueError("leakage_tolerance must be in (0, 1]")
        # Same deny-list the control itself applies, enforced at config-load time so a
        # bad config fails before anything is fitted.
        from sirna_ot.baselines.batch_only import assert_context_only

        assert_context_only(self.features)
        return self


class BaselinesConfig(_Base):
    recall_targets: list[float] = Field(default_factory=lambda: [0.90, 0.95, 0.99])
    sidirect: SiDirectBaselineConfig = Field(default_factory=SiDirectBaselineConfig)
    sispotr: SiSpotrBaselineConfig = Field(default_factory=SiSpotrBaselineConfig)
    batch_only: BatchOnlyBaselineConfig = Field(
        default_factory=BatchOnlyBaselineConfig
    )

    @model_validator(mode="after")
    def _targets(self) -> "BaselinesConfig":
        if not self.recall_targets:
            raise ValueError("at least one recall target is required")
        bad = [t for t in self.recall_targets if not 0.0 < t <= 1.0]
        if bad:
            raise ValueError(f"recall targets must be in (0, 1], got {bad}")
        return self


class DeThresholdsConfig(_Base):
    """§5. What counts as "down". Never a constant at a call site."""

    log2fc: float = 0.5
    padj: float = 0.05
    direction: Literal["down", "up", "either"] = "down"

    @model_validator(mode="after")
    def _ranges(self) -> "DeThresholdsConfig":
        if self.log2fc < 0:
            raise ValueError(
                "labels.thresholds.log2fc is a magnitude and must be non-negative; "
                "direction is set by `direction`, not by the threshold's sign"
            )
        if not 0.0 < self.padj <= 1.0:
            raise ValueError("labels.thresholds.padj must be in (0, 1]")
        return self


class ExpressionFilterConfig(_Base):
    """§5. A transcript that cannot be observed to fall leaves the denominator too."""

    min_baseline: float = 0.0
    shared_across_conditions: bool = False

    @model_validator(mode="after")
    def _non_negative(self) -> "ExpressionFilterConfig":
        if self.min_baseline < 0:
            raise ValueError("labels.expression_filter.min_baseline must be >= 0")
        return self


class LabelsConfig(_Base):
    """§5 -- Phase 3. The acceptance criterion is that `strategy` is the whole switch."""

    strategy: Literal["de_count", "seed_enrichment", "binary", "transcript_level"] = (
        "seed_enrichment"
    )
    thresholds: DeThresholdsConfig = Field(default_factory=DeThresholdsConfig)
    expression_filter: ExpressionFilterConfig = Field(
        default_factory=ExpressionFilterConfig
    )
    detection_power_correction: bool = True
    n_expression_strata: int = 10
    combine_replicates: bool = True
    replicate_statistic: Literal["median", "mean"] = "median"
    #: No "average" member, on purpose: averaging a compound across doses or cell
    #: systems is anti-pattern §10. A config that cannot express it cannot request it.
    condition_policy: Literal["stratify", "restrict"] = "stratify"
    restrict_cell_systems: list[str] | None = None
    restrict_dose_band: list[float] | None = None
    condition_on_dose: bool = False
    exclude_on_target: bool = True
    exclude_pathway_genes: list[str] = Field(default_factory=list)
    binary_source: Literal["de_count", "seed_enrichment"] = "de_count"
    binary_threshold: float = 50.0

    @model_validator(mode="after")
    def _coherent(self) -> "LabelsConfig":
        if self.n_expression_strata < 1:
            raise ValueError("labels.n_expression_strata must be at least 1")
        if self.condition_policy == "restrict" and not (
            self.restrict_cell_systems or self.restrict_dose_band
        ):
            raise ValueError(
                "labels.condition_policy is 'restrict' but neither "
                "restrict_cell_systems nor restrict_dose_band is set; restricting to "
                "nothing is a no-op dressed as a decision"
            )
        if self.restrict_dose_band is not None and len(self.restrict_dose_band) != 2:
            raise ValueError("labels.restrict_dose_band must be [low, high]")
        return self

    def to_label_config(self):
        """Build the runtime `LabelConfig`. Imported lazily to keep config.py light."""
        from sirna_ot.labels.assemble import LabelConfig
        from sirna_ot.labels.de import DeThresholds, ExpressionFilter

        return LabelConfig(
            strategy=self.strategy,
            thresholds=DeThresholds(
                log2fc=self.thresholds.log2fc,
                padj=self.thresholds.padj,
                direction=self.thresholds.direction,
            ),
            expression_filter=ExpressionFilter(
                min_baseline=self.expression_filter.min_baseline,
                shared_across_conditions=self.expression_filter.shared_across_conditions,
            ),
            detection_power_correction=self.detection_power_correction,
            n_expression_strata=self.n_expression_strata,
            combine_replicates=self.combine_replicates,
            replicate_statistic=self.replicate_statistic,
            condition_policy=self.condition_policy,
            restrict_cell_systems=(
                tuple(self.restrict_cell_systems) if self.restrict_cell_systems else None
            ),
            restrict_dose_band=(
                (self.restrict_dose_band[0], self.restrict_dose_band[1])
                if self.restrict_dose_band
                else None
            ),
            condition_on_dose=self.condition_on_dose,
            exclude_on_target=self.exclude_on_target,
            exclude_pathway_genes=tuple(self.exclude_pathway_genes),
            binary_source=self.binary_source,
            binary_threshold=self.binary_threshold,
        )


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


class ComplianceConfig(_Base):
    """Licence clearance for this run (§5.1). Enforced, not documented.

    `phase: research` permits components under a research-only licence; `deliverable`
    forbids them. `mode_client.yaml` pins `deliverable`, so a client-mode run cannot
    enable one even by accident.
    """

    phase: Literal["research", "deliverable"] = "research"
    #: Research-only components this run may use. Each must also be declared at its
    #: point of use via `compliance.require_component`, so a dependency cannot be
    #: silent. Unknown names are rejected rather than ignored.
    research_only_enabled: list[str] = Field(default_factory=list)

    @model_validator(mode="after")
    def _clearance(self) -> "ComplianceConfig":
        from sirna_ot.compliance import assert_phase_allows, validate_declared

        cleaned = validate_declared(self.research_only_enabled)
        object.__setattr__(self, "research_only_enabled", cleaned)
        assert_phase_allows(self.phase, cleaned)
        return self


class Config(_Base):
    schema_version: int
    mode: str
    compliance: ComplianceConfig = Field(default_factory=ComplianceConfig)
    determinism: DeterminismConfig = Field(default_factory=DeterminismConfig)
    paths: PathsConfig = Field(default_factory=PathsConfig)
    refdata: RefdataConfig
    enumeration: EnumerationConfig = Field(default_factory=EnumerationConfig)
    baselines: BaselinesConfig = Field(default_factory=BaselinesConfig)
    labels: LabelsConfig = Field(default_factory=LabelsConfig)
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

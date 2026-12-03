"""The four label strategies behind one interface (§5), and the switch between them.

Acceptance criterion: **switching label strategy is a one-line config change.** That is
why every strategy is constructed from the same `LabelConfig` by `build_strategy`, and
why they all return the same `LabelSet` type. Nothing downstream branches on which
strategy produced a label; it reads `LabelSet.unit` and `LabelSet.values`.

The unit is a (compound, condition) pair, not a compound
--------------------------------------------------------
Three of the four strategies are "compound-level" in the literature. Here they are
*unit*-level, where a unit is (compound, condition). A compound measured in HepG2 and
Huh7 produces two labels and keeps them. This is the code-level enforcement of §5's
"dose and cell system as covariates, not averaged away" -- there is no key in this
module under which a compound's conditions could be collapsed.
"""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any, Literal, Protocol, runtime_checkable

from sirna_ot.labels.dataset import LabelledDataset
from sirna_ot.labels.de import (
    DeThresholds,
    ExpressionFilter,
    ExpressionStrata,
    StratifiedCount,
    background_rates,
    power_profile,
    stratified_count,
)
from sirna_ot.labels.records import Condition, LabelError, Measurement
from sirna_ot.labels.seed_enrichment import (
    EnrichmentResult,
    InternalSeedAnnotator,
    SeedAnnotator,
    enrichment,
)

STRATEGY_NAMES = (
    "de_count",
    "seed_enrichment",
    "binary",
    "transcript_level",
)

LabelUnit = Literal["compound_condition", "compound_condition_transcript"]

#: The key a label is stored under. For unit-level strategies the transcript slot is
#: None -- present rather than absent so one dict shape serves both unit types.
LabelKey = tuple[str, tuple[str, ...], str | None]


@dataclass(frozen=True)
class LabelConfig:
    """Every Phase-3 decision that changes the problem, in one place (§5).

    Each field is a decision the spec says must be explicit "never inherited silently
    from whatever a pipeline emitted".
    """

    #: The one-line switch.
    strategy: str = "seed_enrichment"

    thresholds: DeThresholds = field(default_factory=DeThresholds)
    expression_filter: ExpressionFilter = field(default_factory=ExpressionFilter)

    #: Detection-power correction. When True, unit-level counts are reported as an
    #: excess over the expression-matched background rather than as a raw count.
    detection_power_correction: bool = True
    n_expression_strata: int = 10

    #: Combine true replicates within one condition. A *separate* operation from
    #: anything to do with conditions -- see `LabelledDataset.combine_replicates`.
    combine_replicates: bool = True
    replicate_statistic: Literal["median", "mean"] = "median"

    #: How conditions are handled. "stratify" keeps every condition as its own labelled
    #: unit. "restrict" narrows to a comparable band and says what it dropped. There is
    #: deliberately no "average": §10 lists averaging a compound across doses or cell
    #: systems as an anti-pattern, and the way to forbid it is to not implement it.
    condition_policy: Literal["stratify", "restrict"] = "stratify"
    restrict_cell_systems: tuple[str, ...] | None = None
    restrict_dose_band: tuple[float, float] | None = None

    #: Set True only when the analysis genuinely conditions on dose. Validated against
    #: the data: asserting it on a dataset that records no dose is a refusal, not a
    #: warning, because the claim would reach a report unchallenged.
    condition_on_dose: bool = False

    #: §5.1: exclude the intended target "and its immediate pathway".
    exclude_on_target: bool = True
    #: Gene symbols forming the intended target's immediate pathway. Empty means no
    #: pathway set was supplied; `describe()` says so rather than implying the
    #: exclusion was performed.
    exclude_pathway_genes: tuple[str, ...] = ()

    #: Binary strategy: which underlying quantity to threshold, and where.
    binary_source: Literal["de_count", "seed_enrichment"] = "de_count"
    binary_threshold: float = 50.0

    def __post_init__(self) -> None:
        if self.strategy not in STRATEGY_NAMES:
            raise LabelError(
                f"unknown label strategy {self.strategy!r}; "
                f"expected one of {list(STRATEGY_NAMES)}"
            )
        # A `Literal` annotation is not enforced at runtime, so the values are checked
        # here. This is the line that actually makes cross-condition averaging
        # unavailable: without it, condition_policy="average" would be accepted and
        # then silently fall through to the `stratify` branch, which is worse than
        # either honouring or rejecting it.
        if self.condition_policy not in {"stratify", "restrict"}:
            raise LabelError(
                f"unknown condition_policy {self.condition_policy!r}; expected "
                "'stratify' or 'restrict'. There is deliberately no 'average': "
                "averaging a compound's measurements across doses or cell systems is "
                "anti-pattern §10 -- it destroys the structure that explains the "
                "variation. Use 'restrict' to narrow to a comparable band instead."
            )
        if self.replicate_statistic not in {"median", "mean"}:
            raise LabelError(
                f"unknown replicate_statistic {self.replicate_statistic!r}; "
                "expected 'median' or 'mean'"
            )
        if self.binary_source not in {"de_count", "seed_enrichment"}:
            raise LabelError(
                f"unknown binary_source {self.binary_source!r}; expected 'de_count' "
                "or 'seed_enrichment'"
            )
        if self.condition_policy == "restrict" and not (
            self.restrict_cell_systems or self.restrict_dose_band
        ):
            raise LabelError(
                "condition_policy='restrict' needs restrict_cell_systems or "
                "restrict_dose_band; restricting to nothing is a no-op dressed as a "
                "decision"
            )
        if self.n_expression_strata < 1:
            raise LabelError("n_expression_strata must be at least 1")

    def describe(self) -> dict[str, Any]:
        return {
            "strategy": self.strategy,
            "thresholds": self.thresholds.describe(),
            "expression_filter": {
                "min_baseline": self.expression_filter.min_baseline,
                "shared_across_conditions": self.expression_filter.shared_across_conditions,
            },
            "detection_power_correction": self.detection_power_correction,
            "n_expression_strata": self.n_expression_strata,
            "combine_replicates": self.combine_replicates,
            "replicate_statistic": self.replicate_statistic,
            "condition_policy": self.condition_policy,
            "condition_on_dose": self.condition_on_dose,
            "exclude_on_target": self.exclude_on_target,
            "exclude_pathway_genes": list(self.exclude_pathway_genes),
            "pathway_exclusion_performed": bool(self.exclude_pathway_genes),
            "pathway_note": (
                "no pathway gene set was supplied, so the exclusion is target-only; "
                "§5.1 asks for the intended target 'and its immediate pathway' and the "
                "second half has not been applied"
                if not self.exclude_pathway_genes
                else f"{len(self.exclude_pathway_genes)} pathway gene(s) excluded"
            ),
            "binary_source": self.binary_source,
            "binary_threshold": self.binary_threshold,
        }


@dataclass(frozen=True)
class LabelSet:
    """Labels plus everything needed to say what they mean."""

    strategy: str
    unit: LabelUnit
    values: Mapping[LabelKey, float]
    config: dict[str, Any]
    #: Per-unit working: counts, enrichment tables, whatever the strategy computed.
    detail: Mapping[LabelKey, dict[str, Any]] = field(default_factory=dict)
    notes: tuple[str, ...] = field(default_factory=tuple)
    diagnostics: dict[str, Any] = field(default_factory=dict)

    @property
    def n(self) -> int:
        return len(self.values)

    def compounds(self) -> set[str]:
        return {key[0] for key in self.values}

    def binarise(self, threshold: float) -> dict[LabelKey, int]:
        return {key: int(value >= threshold) for key, value in self.values.items()}

    def describe(self) -> dict[str, Any]:
        finite = [v for v in self.values.values() if math.isfinite(v)]
        return {
            "strategy": self.strategy,
            "unit": self.unit,
            "n_labels": len(self.values),
            "n_compounds": len(self.compounds()),
            "value_min": min(finite) if finite else None,
            "value_max": max(finite) if finite else None,
            "value_mean": (sum(finite) / len(finite)) if finite else None,
            "notes": list(self.notes),
            "config": self.config,
            "diagnostics": self.diagnostics,
        }


@runtime_checkable
class LabelStrategy(Protocol):
    """The one interface. Four implementations, one return type."""

    name: str
    unit: LabelUnit

    def label(self, dataset: LabelledDataset) -> LabelSet: ...

    def describe(self) -> dict[str, Any]: ...


# ---------------------------------------------------------------------------
# shared preparation
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class _Prepared:
    dataset: LabelledDataset
    measurements: tuple[Measurement, ...]
    strata: ExpressionStrata
    rates: dict[int, float]
    notes: tuple[str, ...]
    diagnostics: dict[str, Any]


def _prepare(dataset: LabelledDataset, config: LabelConfig) -> _Prepared:
    """Apply everything that is shared by all four strategies, once.

    Order matters and is fixed here rather than left to each strategy: replicates are
    combined first (so the filter and the strata see one row per transcript), then
    conditions are handled, then the expression filter, then the strata are fitted on
    what survived. Fitting strata before filtering would bin against transcripts that
    are not in the measurable set.
    """
    notes: list[str] = []

    if config.condition_on_dose and not dataset.integrity.dose_recorded:
        raise LabelError(
            "config.condition_on_dose is True but this dataset records no dose for at "
            "least some measurements. Off-target burden is steeply dose-dependent (§5), "
            "so conditioning on an unrecorded covariate would put an unsupported claim "
            "into the report. Set condition_on_dose=False and state the limitation, or "
            "supply dose."
        )

    working = dataset
    if config.combine_replicates:
        working = working.combine_replicates(statistic=config.replicate_statistic)
        notes.append(
            f"true replicates within each condition combined using "
            f"{config.replicate_statistic}; no cross-condition aggregation performed"
        )
    else:
        notes.append(
            "replicates NOT combined: each replicate row is its own measurement"
        )

    if config.condition_policy == "restrict":
        working = working.restrict_to(
            cell_systems=config.restrict_cell_systems,
            dose_band=config.restrict_dose_band,
        )
        notes.append(
            "conditions restricted to a comparable band; dropped measurements are "
            "reported, not averaged in"
        )
    else:
        notes.append(
            f"conditions stratified: {len(working.conditions())} condition(s) kept as "
            "separate labelled units"
        )

    measurements = [
        m
        for m in working.measurements
        if not (config.exclude_on_target and m.is_on_target)
    ]
    excluded_on_target = len(working.measurements) - len(measurements)
    if config.exclude_pathway_genes:
        blocked = {g.upper() for g in config.exclude_pathway_genes}
        before = len(measurements)
        measurements = [
            m for m in measurements if (m.gene_name or "").upper() not in blocked
        ]
        notes.append(
            f"excluded {before - len(measurements)} measurement(s) on "
            f"{len(blocked)} pathway gene(s)"
        )
    else:
        notes.append(
            "no pathway gene set supplied: the §5.1 exclusion is target-only, and the "
            "intended target's immediate pathway remains in the off-target set"
        )
    notes.append(f"excluded {excluded_on_target} on-target measurement(s)")

    filtered, filter_record = config.expression_filter.apply(measurements)
    if not filtered:
        raise LabelError(
            "the expression filter removed every measurement; nothing can be labelled"
        )
    if "note_upstream_filter" in filter_record:
        notes.append(filter_record["note_upstream_filter"])

    strata = ExpressionStrata.fit(filtered, n_bins=config.n_expression_strata)
    rates = background_rates(filtered, config.thresholds, strata)
    profile = power_profile(filtered, config.thresholds, strata)
    if profile["verdict"] == "approximately flat":
        notes.append(
            "detection power is approximately flat across expression strata here "
            f"(top/bottom call-rate ratio {profile['top_over_bottom_call_rate']:.2f}), "
            "so the power correction is available but is doing little work on this "
            "dataset"
        )

    return _Prepared(
        dataset=working,
        measurements=tuple(filtered),
        strata=strata,
        rates=rates,
        notes=tuple(notes),
        diagnostics={
            "expression_filter": filter_record,
            "detection_power": profile,
            "n_units": len(working.units()),
            "dataset": working.describe(),
        },
    )


def _by_unit(prepared: _Prepared) -> dict[tuple[str, tuple[str, ...]], list[Measurement]]:
    buckets: dict[tuple[str, tuple[str, ...]], list[Measurement]] = {}
    for m in prepared.measurements:
        buckets.setdefault((m.compound_id, m.condition.key), []).append(m)
    return buckets


# ---------------------------------------------------------------------------
# 1. DE-count
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class DeCountStrategy:
    """§5.1. How many transcripts fell, excluding the intended target.

    With `detection_power_correction` on, the value is the **excess** over the
    expression-matched background rather than the raw count, so a compound is not
    rewarded for having been assayed deeply.
    """

    config: LabelConfig
    name: str = "de_count"
    unit: LabelUnit = "compound_condition"

    def label(self, dataset: LabelledDataset) -> LabelSet:
        prepared = _prepare(dataset, self.config)
        values: dict[LabelKey, float] = {}
        detail: dict[LabelKey, dict[str, Any]] = {}
        for (compound_id, condition_key), group in sorted(_by_unit(prepared).items()):
            counted: StratifiedCount = stratified_count(
                group, self.config.thresholds, prepared.strata, prepared.rates
            )
            key: LabelKey = (compound_id, condition_key, None)
            values[key] = (
                counted.excess
                if self.config.detection_power_correction
                else float(counted.observed)
            )
            detail[key] = counted.describe()
        note = (
            "value is the detection-power-corrected excess over the expression-matched "
            "background"
            if self.config.detection_power_correction
            else "value is the raw count of downregulated transcripts"
        )
        return LabelSet(
            strategy=self.name,
            unit=self.unit,
            values=values,
            config=self.config.describe(),
            detail=detail,
            notes=prepared.notes + (note,),
            diagnostics=prepared.diagnostics,
        )

    def describe(self) -> dict[str, Any]:
        return {"strategy": self.name, "unit": self.unit, **self.config.describe()}


# ---------------------------------------------------------------------------
# 2. Seed-enrichment (preferred)
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class SeedEnrichmentStrategy:
    """§5.2, the preferred strategy. Stratified log odds ratio per unit.

    `regions` supplies the 3' UTR sequence per transcript for the annotator to search.
    A `SuppliedSeedAnnotator` ignores it, which is why it may be empty -- but the
    annotator's provenance then says the annotation was not ours.
    """

    config: LabelConfig
    annotator: SeedAnnotator = field(default_factory=InternalSeedAnnotator)
    regions: Mapping[str, str] = field(default_factory=dict)
    name: str = "seed_enrichment"
    unit: LabelUnit = "compound_condition"

    def label(self, dataset: LabelledDataset) -> LabelSet:
        prepared = _prepare(dataset, self.config)
        records = prepared.dataset.by_compound
        values: dict[LabelKey, float] = {}
        detail: dict[LabelKey, dict[str, Any]] = {}
        undefined = 0

        # Cached per guide sequence, and *extended* when a later unit brings transcripts
        # the cache has not seen. Keying the cache on anything but the guide (the set
        # size, say) would let two different transcript sets collide under one key and
        # silently annotate a unit against another unit's transcripts.
        annotation_cache: dict[str, dict[str, str | None]] = {}
        for (compound_id, condition_key), group in sorted(_by_unit(prepared).items()):
            guide = records[compound_id].guide
            transcripts = {m.transcript_id for m in group}
            status = annotation_cache.setdefault(guide.upper(), {})
            missing = sorted(transcripts - set(status))
            if missing:
                status.update(
                    self.annotator.annotate(
                        guide, {t: self.regions.get(t, "") for t in missing}
                    )
                )

            result: EnrichmentResult = enrichment(
                group, status, self.config.thresholds, prepared.strata
            )
            key: LabelKey = (compound_id, condition_key, None)
            values[key] = result.score
            detail[key] = result.describe()
            if not result.is_defined:
                undefined += 1

        notes = prepared.notes + (
            "value is the Mantel-Haenszel log odds ratio of being called down given a "
            "seed match, stratified by baseline expression",
            f"seed annotation provenance: {self.annotator.provenance}",
        )
        if undefined:
            notes = notes + (
                f"{undefined} of {len(values)} unit(s) had an undefined odds ratio and "
                "were scored 0 (no enrichment); they are identifiable in `detail`",
            )
        diagnostics = dict(prepared.diagnostics)
        diagnostics["annotator"] = self.annotator.describe()
        return LabelSet(
            strategy=self.name,
            unit=self.unit,
            values=values,
            config=self.config.describe(),
            detail=detail,
            notes=notes,
            diagnostics=diagnostics,
        )

    def describe(self) -> dict[str, Any]:
        return {
            "strategy": self.name,
            "unit": self.unit,
            "annotator": self.annotator.describe(),
            **self.config.describe(),
        }


# ---------------------------------------------------------------------------
# 3. Binary clean / promiscuous
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class BinaryStrategy:
    """§5.3. A thresholded view of (1) or (2), "for presentation".

    It wraps another strategy rather than recomputing, so the binary label and the
    continuous one can never disagree about the underlying quantity. The threshold is
    config and travels in `notes`, because a clean/promiscuous call with an unstated
    cut-off is not interpretable.
    """

    config: LabelConfig
    annotator: SeedAnnotator | None = None
    regions: Mapping[str, str] = field(default_factory=dict)
    name: str = "binary"
    unit: LabelUnit = "compound_condition"

    def _inner(self) -> LabelStrategy:
        if self.config.binary_source == "seed_enrichment":
            return SeedEnrichmentStrategy(
                config=self.config,
                annotator=self.annotator or InternalSeedAnnotator(),
                regions=self.regions,
            )
        return DeCountStrategy(config=self.config)

    def label(self, dataset: LabelledDataset) -> LabelSet:
        inner = self._inner().label(dataset)
        threshold = self.config.binary_threshold
        binary = {key: float(value >= threshold) for key, value in inner.values.items()}
        n_positive = int(sum(binary.values()))
        return LabelSet(
            strategy=self.name,
            unit=self.unit,
            values=binary,
            config=self.config.describe(),
            detail=inner.detail,
            notes=inner.notes
            + (
                f"binarised from '{self.config.binary_source}' at a threshold of "
                f"{threshold:g}: {n_positive} of {len(binary)} unit(s) called promiscuous",
                "a clean/promiscuous call is only as meaningful as the threshold behind "
                "it; the threshold is config and is reported with the label",
            ),
            diagnostics=inner.diagnostics,
        )

    def describe(self) -> dict[str, Any]:
        return {
            "strategy": self.name,
            "unit": self.unit,
            "source": self.config.binary_source,
            "threshold": self.config.binary_threshold,
            **self.config.describe(),
        }


# ---------------------------------------------------------------------------
# 4. Transcript-level
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class TranscriptLevelStrategy:
    """§5.4. One label per (compound, condition, transcript).

    The spec calls this the "highest risk of self-deception", and the risk is
    structural: the unit count jumps from hundreds to millions, so a row-level split
    looks enormously well-powered while the actual number of independent compounds is
    unchanged. `diagnostics['nesting']` reports both counts together so the inflation
    is visible in the artefact, and the harness's project-disjoint split is what
    actually prevents it.
    """

    config: LabelConfig
    name: str = "transcript_level"
    unit: LabelUnit = "compound_condition_transcript"

    def label(self, dataset: LabelledDataset) -> LabelSet:
        prepared = _prepare(dataset, self.config)
        values: dict[LabelKey, float] = {}
        for m in prepared.measurements:
            values[(m.compound_id, m.condition.key, m.transcript_id)] = float(
                self.config.thresholds.calls(m)
            )

        n_rows = len(values)
        n_compounds = len({key[0] for key in values})
        n_units = len({(key[0], key[1]) for key in values})
        n_projects = len(
            {
                r.project_id
                for r in prepared.dataset.records
                if r.project_id is not None
            }
        )
        diagnostics = dict(prepared.diagnostics)
        diagnostics["nesting"] = {
            "rows": n_rows,
            "compound_conditions": n_units,
            "compounds": n_compounds,
            "projects": n_projects,
            "rows_per_compound": n_rows / n_compounds if n_compounds else None,
            "warning": (
                f"{n_rows} labelled rows rest on {n_compounds} compounds in "
                f"{n_projects} project(s). Rows are not samples (principle 1): any "
                "metric computed on a row-level split here is inflated by roughly the "
                "rows-per-compound factor, and only a project-disjoint split is "
                "reportable."
            ),
        }
        positives = int(sum(values.values()))
        return LabelSet(
            strategy=self.name,
            unit=self.unit,
            values=values,
            config=self.config.describe(),
            notes=prepared.notes
            + (
                f"{positives} of {n_rows} (compound, condition, transcript) rows called "
                f"down ({100 * positives / n_rows:.3f}%)",
                diagnostics["nesting"]["warning"],
            ),
            diagnostics=diagnostics,
        )

    def describe(self) -> dict[str, Any]:
        return {"strategy": self.name, "unit": self.unit, **self.config.describe()}


# ---------------------------------------------------------------------------
# the one-line switch
# ---------------------------------------------------------------------------


def build_strategy(
    config: LabelConfig,
    *,
    annotator: SeedAnnotator | None = None,
    regions: Mapping[str, str] | None = None,
) -> LabelStrategy:
    """Construct the configured strategy. This is the acceptance criterion's one line.

    Every strategy takes the same `LabelConfig`; changing `config.strategy` changes the
    label and nothing else in the call site.
    """
    regions = regions or {}
    if config.strategy == "de_count":
        return DeCountStrategy(config=config)
    if config.strategy == "seed_enrichment":
        return SeedEnrichmentStrategy(
            config=config,
            annotator=annotator or InternalSeedAnnotator(),
            regions=regions,
        )
    if config.strategy == "binary":
        return BinaryStrategy(config=config, annotator=annotator, regions=regions)
    if config.strategy == "transcript_level":
        return TranscriptLevelStrategy(config=config)
    raise LabelError(f"unknown label strategy {config.strategy!r}")

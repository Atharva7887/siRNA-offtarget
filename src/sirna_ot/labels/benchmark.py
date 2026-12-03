"""The bridge from Phase-3 labels to the Phase-2 baselines and the §6.3 harness.

Phase 1 enumerates hybridisation events, Phase 2 scores them, Phase 3 says what "an
off-target" *was* in a measured dataset. Nothing joined the three. This module is that
join, and it exists as its own file because every way of getting the join wrong is
quiet: a dropped `project_id` downgrades the headline split, a compound attribute that
slips into `context` disarms the negative control, a continuous label silently
thresholded at zero changes what the metric means, and a unit-level label broadcast
over transcripts inflates average precision by a factor nobody wrote down.

Each of those is refused or recorded here rather than left to review.

What a "label" is attached to
-----------------------------
`LabelSet.unit` takes two values and they are *not* interchangeable:

* ``compound_condition_transcript`` -- one label per (compound, condition, transcript).
  This is the Level-2 prediction unit, so each label becomes exactly one `Instance`.

* ``compound_condition`` -- one label per (compound, condition): "this compound is
  promiscuous in this cell system". There is no per-transcript truth in it. The
  `Instance` grid is still per transcript, so the label is **broadcast**: every
  transcript of the unit carries the unit's label. See `BROADCAST_WARNING` for what
  that does to the metrics; it is attached to the report, not only to this docstring.

Determinism
-----------
Every iteration here is over a sorted key. Nothing reaches the output in the order a
`set` or a `dict` happened to be built in, so two runs on the same inputs produce
byte-identical instances, labels and provenance.
"""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any, Literal

from sirna_ot.baselines.base import Instance
from sirna_ot.baselines.batch_only import BatchOnlyControl, assert_context_only
from sirna_ot.baselines.build import build_batch_only, build_sequence_baselines
from sirna_ot.baselines.metrics import DEFAULT_RECALL_TARGETS
from sirna_ot.config import Config
from sirna_ot.enumerate.seed import SEED_SITE_CLASSES
from sirna_ot.labels.assemble import LabelSet
from sirna_ot.labels.dataset import LabelledDataset
from sirna_ot.labels.records import NOT_RECORDED, Condition, LabelError
from sirna_ot.validation.harness import ValidationReport, run_validation
from sirna_ot.validation.splits import SPLIT_TYPES, SplitType


class BenchmarkError(LabelError):
    """A refusal raised while joining labels to instances.

    Subclasses `LabelError` so a caller already catching Phase-3 refusals catches these
    too: they are the same class of problem -- the data cannot support the label the
    caller is asking to attach to it.
    """


#: Keys a `(guide, transcript)` site-count dict may use. Anything else is a refusal
#: rather than a silent zero, because `pots_score` weights exactly these four and an
#: unrecognised class would contribute nothing while looking like it contributed.
SITE_CLASSES: tuple[str, ...] = SEED_SITE_CLASSES

#: Strategies whose `LabelSet.values` are already 0/1 by construction. Used only to
#: decide whether a threshold is *required*; it is never used to invent one.
BINARY_STRATEGIES: tuple[str, ...] = ("binary", "transcript_level")

BROADCAST_WARNING = (
    "LABEL IS UNIT-LEVEL, BROADCAST OVER TRANSCRIPTS. The label says whether a "
    "(compound, condition) is promiscuous; it does not say which transcripts fell. "
    "Every transcript of a positive unit is therefore labelled positive. Three "
    "consequences, none of them cosmetic: (1) the positive rate is the fraction of "
    "transcripts belonging to promiscuous units, not the fraction of transcripts that "
    "actually fell, and average precision scales directly with that rate -- these AP "
    "numbers are not comparable with a transcript-level run and are far larger for an "
    "arithmetic reason, not a modelling one; (2) a per-transcript scorer such as "
    "sispotr_pots is asked to predict a constant within each unit, so all of its "
    "within-unit discrimination is scored as noise and its AUROC is bounded above by "
    "the AUROC of its per-unit mean score; (3) the number of labelled rows is "
    "transcripts-per-unit times the number of independent labels, so any row-level "
    "reading of n is inflated by exactly that factor. Only the project-disjoint split "
    "and the cluster bootstrap keep the interval honest."
)

NO_NEAR_MATCH_WARNING = (
    "NEAR-MATCH GEOMETRY WAS NOT SUPPLIED. Every instance carries "
    "mismatch_positions=None, which SiDirectRule reads as 'no near-match site' and "
    "scores with a specificity deficit of 0. Its score is then "
    "1000 * 0 + seed_Tm = seed_Tm, i.e. identical to sidirect_seed_tm: the two "
    "baselines collapse into one and any agreement between them is tautological. Run "
    "the near-match route and pass mismatch_positions, or read the two sidirect rows "
    "as a single result."
)

_MISSING_PAIR_RATIONALE = (
    "The seed route emits one row per site found (see `enumerate/run.py: "
    "seed_site_search`), so a (guide, transcript) pair with zero sites produces no row "
    "at all and is simply absent from an aggregated site_counts. Absence of a pair is "
    "therefore a legitimate zero -- but only for a guide that was enumerated. A guide "
    "absent from site_counts entirely was never run, and zero-filling it would hand "
    "every one of its transcripts the safest possible POTS score (0.0) precisely where "
    "we know least, which biases the comparison in one direction rather than adding "
    "noise. Hence: missing pair -> explicit zeros, missing guide -> refusal."
)


# ---------------------------------------------------------------------------
# provenance
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class BenchmarkInputs:
    """Instances, labels, and everything needed to say what the labels mean.

    `build_instances` returns only the first two, because that is the pair the
    baselines and the harness consume. This object is what carries the threshold, the
    broadcast factor and the site-count bookkeeping into the report, so no number is
    ever printed without them.
    """

    instances: tuple[Instance, ...]
    labels: tuple[int, ...]
    label_strategy: str
    label_unit: str
    label_threshold: float | None
    provenance: dict[str, Any]

    @property
    def n_positive(self) -> int:
        return sum(self.labels)

    @property
    def positive_rate(self) -> float | None:
        return self.n_positive / len(self.labels) if self.labels else None

    def describe(self) -> dict[str, Any]:
        return {
            "label_strategy": self.label_strategy,
            "label_unit": self.label_unit,
            "label_threshold": self.label_threshold,
            "n_instances": len(self.instances),
            "n_positive": self.n_positive,
            "positive_rate": self.positive_rate,
            **self.provenance,
        }


# ---------------------------------------------------------------------------
# context
# ---------------------------------------------------------------------------


def experiment_context(condition: Condition) -> dict[str, str]:
    """The `Instance.context` for a condition: experiment facts, nothing else.

    `Condition` is a mixture by design -- it is the experimental context *of a
    measurement of a compound*. Only the experimental half may cross into `context`,
    because the batch-only control reads `context` and nothing else, and a single
    compound-derived key there turns the mandatory negative control into a weak model
    of the compound (§4.3). `Condition.extra` is free-form, so the assembled key set is
    run through `assert_context_only` rather than trusted.

    `dose_band` carries the recorded dose verbatim (`Dose.key`, e.g. ``"10nM"``). A
    coarser banding is a modelling decision and is not invented here; an unrecorded
    dose is `NOT_RECORDED`, never `0` or `""`, so "no dose was reported" cannot be
    confused with a dose that happened to be low.
    """
    context: dict[str, str] = {
        "cell_system": condition.cell_system,
        "dose_band": condition.dose.key if condition.dose else NOT_RECORDED,
        "timepoint": condition.timepoint or NOT_RECORDED,
        "platform": condition.platform or NOT_RECORDED,
    }
    for key in sorted(condition.extra):
        if key in context:
            raise BenchmarkError(
                f"condition extra {key!r} collides with a core context field. Rename it: "
                "silently overwriting the core field would change what the batch-only "
                "control is conditioned on without anything saying so."
            )
        context[key] = str(condition.extra[key])
    assert_context_only(sorted(context))
    return context


# ---------------------------------------------------------------------------
# labels -> 0/1
# ---------------------------------------------------------------------------


def _binarise(label_set: LabelSet, threshold: float | None) -> dict[Any, int]:
    """Turn `LabelSet.values` into the ints the harness requires.

    The threshold is required rather than defaulted whenever the label is continuous.
    A default would pick a cut-off on the caller's behalf and that cut-off *is* the
    label: a seed-enrichment log odds ratio thresholded at 0 and at 1 define different
    positive sets, and the resulting AUROC would be reported as if it answered one
    question when it answered another.
    """
    values = label_set.values
    if not values:
        raise BenchmarkError("the label set is empty; there is nothing to benchmark")

    nan_keys = sorted(
        (str(key) for key, value in values.items() if math.isnan(value)),
    )
    if nan_keys:
        raise BenchmarkError(
            f"{len(nan_keys)} label value(s) are NaN, e.g. {nan_keys[:3]}. NaN compares "
            "False against any threshold, so these units would be silently labelled "
            "negative. Fix the strategy or drop the units with a stated reason."
        )

    looks_binary = all(value in (0.0, 1.0) for value in values.values())
    if threshold is None:
        if not (looks_binary and label_set.strategy in BINARY_STRATEGIES):
            finite = [v for v in values.values() if math.isfinite(v)]
            span = f"[{min(finite):g}, {max(finite):g}]" if finite else "(no finite values)"
            raise BenchmarkError(
                f"label strategy {label_set.strategy!r} produces continuous values in "
                f"{span}, so a threshold is required to make the 0/1 labels the harness "
                "takes. Pass `threshold=`; there is deliberately no default, because the "
                "cut-off is part of the label definition and a metric computed against "
                "an unstated cut-off is not interpretable. "
                f"Strategies that need no threshold: {list(BINARY_STRATEGIES)}."
            )
        return {key: int(values[key]) for key in sorted(values, key=_key_order)}

    binary = label_set.binarise(threshold)
    return {key: binary[key] for key in sorted(binary, key=_key_order)}


def _key_order(key: Any) -> tuple[str, tuple[str, ...], str]:
    """Total order over `LabelKey`, tolerating the `None` transcript slot.

    `None` is not orderable against `str`, so a mixed-unit key set would raise here
    rather than fall back to insertion order -- which is what determinism costs when it
    is left to `sorted` on a raw key.
    """
    compound, condition, transcript = key
    return (compound, tuple(condition), transcript or "")


# ---------------------------------------------------------------------------
# site counts
# ---------------------------------------------------------------------------


def _normalise_site_counts(counts: Mapping[str, int], guide: str, transcript: str) -> dict[str, int]:
    unknown = sorted(set(counts) - set(SITE_CLASSES))
    if unknown:
        raise BenchmarkError(
            f"site_counts[{guide!r}, {transcript!r}] has unrecognised site class(es) "
            f"{unknown}; POTS weights exactly {list(SITE_CLASSES)} and would score an "
            "unrecognised class as if it were not there."
        )
    return {site_class: int(counts.get(site_class, 0)) for site_class in SITE_CLASSES}


_ZERO_SITES: dict[str, int] = {site_class: 0 for site_class in SITE_CLASSES}


# ---------------------------------------------------------------------------
# the join
# ---------------------------------------------------------------------------


def build_benchmark_inputs(
    dataset: LabelledDataset,
    label_set: LabelSet,
    site_counts: Mapping[tuple[str, str], Mapping[str, int]],
    near_match_counts: Mapping[tuple[str, str], Mapping[str, int]] | None = None,
    mismatch_positions: Mapping[tuple[str, str], Sequence[int] | None] | None = None,
    *,
    threshold: float | None = None,
    on_missing_pair: Literal["zero", "error", "skip"] = "zero",
    on_missing_guide: Literal["error", "zero"] = "error",
) -> BenchmarkInputs:
    """Join labels, compound records and enumeration output into scorable instances.

    Parameters
    ----------
    site_counts
        ``(guide.upper(), transcript_id) -> {site class: count}`` from the seed route.
    near_match_counts
        ``(guide.upper(), transcript_id) -> {assessed strand: count}``. A missing pair
        is an empty mapping: no near-match site was found on that transcript, which is
        the ordinary case.
    mismatch_positions
        ``(guide.upper(), transcript_id) -> positions | None``, 1-based in guide
        5'->3' coordinates. `None` -- and a missing pair -- means *no near-match site
        exists*; an empty sequence means a site exists with *zero* mismatches. Those
        are opposite ends of the risk scale (see `Instance.mismatch_positions`), so an
        empty sequence is preserved as `()` and never collapsed to `None`. Passing the
        whole argument as `None` is recorded as `NO_NEAR_MATCH_WARNING`.
    threshold
        Required for a continuous label set. See `_binarise`.
    on_missing_pair, on_missing_guide
        The missing-data policy, below.

    Missing enumeration output
    --------------------------
    A pair absent from `site_counts` is a **legitimate zero**; a *guide* absent from
    `site_counts` altogether is an **error**. Why: the seed route emits one row per
    site *found* (`enumerate/run.py: seed_site_search`), so a (guide, transcript) pair
    with zero sites produces no row at all and is simply absent from an aggregated
    `site_counts`. Absence of a pair is therefore a legitimate zero -- but only for a
    guide that was enumerated. A guide absent from `site_counts` entirely was never
    run, and zero-filling it would hand every one of its transcripts the safest
    possible POTS score (`0.0 * 8mer + ... = 0.0`) precisely where we know least. That
    is a one-directional bias, not noise: it makes an unenumerated compound look clean.

    `on_missing_pair="error"` tightens the first half for a pipeline whose seed route
    does emit explicit zero rows, and `"skip"` drops those instances and says how many.
    `on_missing_guide="zero"` loosens the second half; both are recorded in the
    provenance so a loosened run is visible in the artefact.

    Unit-level labels
    -----------------
    When `label_set.unit == "compound_condition"` the label is broadcast over every
    measured transcript of the unit, after re-applying the two exclusions the label
    config records -- the on-target rows and the `min_baseline` expression floor -- so
    the broadcast covers the same measurable set the label was computed on. The
    `shared_across_conditions` variant of the filter is **not** reconstructed, because
    a unit-level `LabelSet` does not record which transcripts survived it; the
    provenance says so rather than implying the sets match exactly.

    Read `BROADCAST_WARNING` before quoting any precision-style metric from such a run.
    """
    labels_by_key = _binarise(label_set, threshold)
    unit = label_set.unit
    if unit not in ("compound_condition", "compound_condition_transcript"):
        raise BenchmarkError(
            f"unknown label unit {unit!r}; expected 'compound_condition' or "
            "'compound_condition_transcript'"
        )

    records = dataset.by_compound
    conditions = {condition.key: condition for condition in dataset.conditions()}
    grouped = dataset.grouped()
    enumerated_guides = {guide for guide, _ in site_counts}

    exclude_on_target = bool(label_set.config.get("exclude_on_target", True))
    min_baseline = float(
        (label_set.config.get("expression_filter") or {}).get("min_baseline", 0.0)
    )

    instances: list[Instance] = []
    labels: list[int] = []
    notes: list[str] = []

    zero_filled = 0
    skipped_pairs = 0
    missing_guides: set[str] = set()
    empty_units: list[str] = []
    excluded_on_target = 0
    excluded_low_expression = 0
    with_mismatch_geometry = 0
    broadcast_rows = 0

    for key in sorted(labels_by_key, key=_key_order):
        compound_id, condition_key, transcript_slot = key
        label = labels_by_key[key]

        record = records.get(compound_id)
        if record is None:
            raise BenchmarkError(
                f"label references compound {compound_id!r}, which is not in the "
                "dataset. The label set and the dataset were built from different "
                "inputs."
            )
        condition = conditions.get(tuple(condition_key))
        if condition is None:
            raise BenchmarkError(
                f"label references condition {'|'.join(condition_key)!r} for compound "
                f"{compound_id!r}, which is not in the dataset."
            )
        context = experiment_context(condition)
        guide_key = record.guide.upper()

        if transcript_slot is not None:
            transcripts = [transcript_slot]
        else:
            unit_rows = grouped.get((compound_id, tuple(condition_key)))
            if unit_rows is None:
                raise BenchmarkError(
                    f"unit ({compound_id!r}, {'|'.join(condition_key)!r}) carries a "
                    "label but has no measurements in the dataset, so there is no "
                    "transcript grid to broadcast it over."
                )
            kept = []
            for measurement in unit_rows:
                if exclude_on_target and measurement.is_on_target:
                    excluded_on_target += 1
                    continue
                if measurement.baseline_expression < min_baseline:
                    excluded_low_expression += 1
                    continue
                kept.append(measurement)
            transcripts = sorted({measurement.transcript_id for measurement in kept})
            if not transcripts:
                empty_units.append(f"{compound_id}|{'|'.join(condition_key)}")
                continue
            broadcast_rows += len(transcripts)

        for transcript_id in transcripts:
            pair = (guide_key, transcript_id)
            counts = site_counts.get(pair)
            if counts is None:
                if guide_key not in enumerated_guides:
                    missing_guides.add(guide_key)
                    if on_missing_guide == "error":
                        continue  # collected and raised together, below
                    resolved = dict(_ZERO_SITES)
                    zero_filled += 1
                elif on_missing_pair == "error":
                    raise BenchmarkError(
                        f"no site_counts entry for guide {guide_key!r} on transcript "
                        f"{transcript_id!r}, and on_missing_pair='error'. "
                        f"{_MISSING_PAIR_RATIONALE}"
                    )
                elif on_missing_pair == "skip":
                    skipped_pairs += 1
                    continue
                else:
                    resolved = dict(_ZERO_SITES)
                    zero_filled += 1
            else:
                resolved = _normalise_site_counts(counts, guide_key, transcript_id)

            positions = (
                None if mismatch_positions is None else mismatch_positions.get(pair)
            )
            if positions is not None:
                positions = tuple(int(p) for p in positions)
                with_mismatch_geometry += 1

            instances.append(
                Instance(
                    compound_id=compound_id,
                    transcript_id=transcript_id,
                    guide=record.guide,
                    passenger=record.passenger,
                    project_id=record.project_id,
                    site_counts=resolved,
                    near_match_counts=dict(
                        sorted((near_match_counts or {}).get(pair, {}).items())
                    ),
                    mismatch_positions=positions,
                    context=context,
                )
            )
            labels.append(label)

    if missing_guides and on_missing_guide == "error":
        raise BenchmarkError(
            f"{len(missing_guides)} guide(s) appear in the labels but nowhere in "
            f"site_counts, e.g. {sorted(missing_guides)[:3]}. They were never "
            f"enumerated. {_MISSING_PAIR_RATIONALE} Enumerate them, drop their "
            "compounds with a stated reason, or pass on_missing_guide='zero' and "
            "accept the recorded bias."
        )

    if not instances:
        raise BenchmarkError(
            "the join produced no instances. Labels, compound records and site counts "
            "do not overlap."
        )

    # -- provenance ---------------------------------------------------------
    with_project = sum(1 for i in instances if i.project_id is not None)
    projects = sorted({i.project_id for i in instances if i.project_id is not None})

    if unit == "compound_condition":
        n_units = len(labels_by_key) - len(empty_units)
        notes.append(BROADCAST_WARNING)
        notes.append(
            f"{broadcast_rows} instance(s) carry {n_units} independent label(s): "
            f"{broadcast_rows / n_units:.1f} rows per label."
        )
    if mismatch_positions is None:
        notes.append(NO_NEAR_MATCH_WARNING)
    if zero_filled:
        notes.append(
            f"{zero_filled} (guide, transcript) pair(s) were absent from site_counts "
            "and scored with explicit zeros for every site class."
        )
    if skipped_pairs:
        notes.append(
            f"{skipped_pairs} (guide, transcript) pair(s) were dropped as unenumerated "
            "(on_missing_pair='skip'); the metrics below are computed on the remainder."
        )
    if missing_guides:
        notes.append(
            f"{len(missing_guides)} guide(s) were never enumerated and were zero-filled "
            "on request (on_missing_guide='zero'). Their transcripts all carry POTS 0.0, "
            "which is the safest possible score, so any apparent specificity on them is "
            "an artefact."
        )
    if empty_units:
        notes.append(
            f"{len(empty_units)} labelled unit(s) had no measurable transcript left "
            f"after the recorded exclusions and were dropped, e.g. {empty_units[:3]}."
        )
    if with_project < len(instances):
        notes.append(
            f"{len(instances) - with_project} of {len(instances)} instance(s) have no "
            "project_id. The project-disjoint split is the headline (§6.3) and cannot "
            "be formed for them; CompoundRecord.project_id is deliberately not "
            "defaulted to compound_id, because that would report a compound split under "
            "the project split's name."
        )

    provenance: dict[str, Any] = {
        "n_label_values": len(labels_by_key),
        "label_notes": list(label_set.notes),
        "broadcast": {
            "applied": unit == "compound_condition",
            "rows": broadcast_rows,
            "independent_labels": len(labels_by_key) - len(empty_units),
            "rows_per_label": (
                broadcast_rows / (len(labels_by_key) - len(empty_units))
                if unit == "compound_condition" and len(labels_by_key) > len(empty_units)
                else None
            ),
            "excluded_on_target_rows": excluded_on_target,
            "excluded_below_min_baseline": excluded_low_expression,
            "min_baseline_applied": min_baseline,
            "shared_across_conditions_reconstructed": False,
            "warning": BROADCAST_WARNING if unit == "compound_condition" else None,
        },
        "site_counts": {
            "pairs_supplied": len(site_counts),
            "guides_enumerated": len(enumerated_guides),
            "pairs_zero_filled": zero_filled,
            "pairs_skipped": skipped_pairs,
            "guides_missing": sorted(missing_guides),
            "on_missing_pair": on_missing_pair,
            "on_missing_guide": on_missing_guide,
            "policy": _MISSING_PAIR_RATIONALE,
        },
        "near_match": {
            "mismatch_positions_supplied": mismatch_positions is not None,
            "instances_with_a_near_match_site": with_mismatch_geometry,
            "near_match_counts_supplied": near_match_counts is not None,
            "warning": None if mismatch_positions is not None else NO_NEAR_MATCH_WARNING,
        },
        "projects": {
            "instances_with_project_id": with_project,
            "instances_without_project_id": len(instances) - with_project,
            "n_projects": len(projects),
        },
        "context_fields": sorted(instances[0].context),
        "dataset": {"source": dataset.source, "licence": dataset.licence},
        "notes": notes,
    }

    return BenchmarkInputs(
        instances=tuple(instances),
        labels=tuple(labels),
        label_strategy=label_set.strategy,
        label_unit=unit,
        label_threshold=threshold,
        provenance=provenance,
    )


def build_instances(
    dataset: LabelledDataset,
    label_set: LabelSet,
    site_counts: Mapping[tuple[str, str], Mapping[str, int]],
    near_match_counts: Mapping[tuple[str, str], Mapping[str, int]] | None = None,
    mismatch_positions: Mapping[tuple[str, str], Sequence[int] | None] | None = None,
    *,
    threshold: float | None = None,
    on_missing_pair: Literal["zero", "error", "skip"] = "zero",
    on_missing_guide: Literal["error", "zero"] = "error",
) -> tuple[list[Instance], list[int]]:
    """`(instances, labels)` -- the pair the baselines and the harness consume.

    Labels are always `int` 0/1. A continuous `LabelSet` therefore needs an explicit
    `threshold`; see `build_benchmark_inputs`, which this delegates to and which also
    returns the provenance (the threshold, the broadcast factor, the site-count
    bookkeeping) that `score_baselines` carries into the report.
    """
    built = build_benchmark_inputs(
        dataset,
        label_set,
        site_counts,
        near_match_counts,
        mismatch_positions,
        threshold=threshold,
        on_missing_pair=on_missing_pair,
        on_missing_guide=on_missing_guide,
    )
    return list(built.instances), list(built.labels)


# ---------------------------------------------------------------------------
# report
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class BenchmarkReport(ValidationReport):
    """A `ValidationReport` that cannot be rendered without its label definition.

    The §6.3 refusal rule is "no headline metric without a CI and a stated split type".
    This adds the Phase-3 half of the same rule: no headline metric without a stated
    *label*. DE-count and seed-enrichment rank the same compounds at rho = -0.145
    (docs/phase3_labels.md), so a metric quoted without naming its label is not a
    weaker claim than it looks -- it is a different claim than it looks. `render()` and
    `to_dict()` both carry the label block, so there is no path to a metric that drops it.
    """

    label_strategy: str = ""
    label_unit: str = ""
    label_threshold: float | None = None
    label_provenance: dict[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        if not self.label_strategy:
            raise BenchmarkError(
                "a BenchmarkReport must name the label strategy its metrics were "
                "computed against; an unnamed label makes every number below ambiguous."
            )

    def render(self) -> str:
        return render_benchmark(self)

    def to_dict(self) -> dict[str, Any]:
        payload = super().to_dict()
        payload["labels"] = {
            "strategy": self.label_strategy,
            "unit": self.label_unit,
            "threshold": self.label_threshold,
            **self.label_provenance,
        }
        return payload


def _label_header(
    strategy: str, unit: str, threshold: float | None, provenance: Mapping[str, Any]
) -> list[str]:
    lines = [
        "=== label definition (what these metrics are against) ===",
        f"  strategy        {strategy}",
        f"  unit            {unit}",
        f"  threshold       "
        + (
            f"{threshold:g}"
            if threshold is not None
            else "n/a (label is already 0/1 by construction)"
        ),
    ]
    sites = provenance.get("site_counts") or {}
    if sites:
        lines.append(
            f"  site counts     {sites.get('pairs_supplied', 0)} pair(s) supplied, "
            f"{sites.get('pairs_zero_filled', 0)} zero-filled, "
            f"{sites.get('pairs_skipped', 0)} skipped"
        )
    projects = provenance.get("projects") or {}
    if projects:
        lines.append(
            f"  projects        {projects.get('n_projects', 0)} project(s); "
            f"{projects.get('instances_without_project_id', 0)} instance(s) without one"
        )
    for note in provenance.get("notes", ()):
        lines.append(f"  ! {note}")
    return lines


def render_benchmark(
    report: ValidationReport, label_set: LabelSet | None = None
) -> str:
    """The report, headed by the label it was computed against.

    A plain `ValidationReport` does not know its label, so one must be supplied; that
    refusal is the point of the helper. A `BenchmarkReport` already carries it, and
    passing a `label_set` that disagrees with it is an error rather than a silent
    relabelling of someone else's numbers.
    """
    if isinstance(report, BenchmarkReport):
        if label_set is not None and label_set.strategy != report.label_strategy:
            raise BenchmarkError(
                f"report was computed against label strategy "
                f"{report.label_strategy!r} but {label_set.strategy!r} was supplied for "
                "rendering. Rendering it under the other name would mislabel the metrics."
            )
        header = _label_header(
            report.label_strategy,
            report.label_unit,
            report.label_threshold,
            report.label_provenance,
        )
    elif label_set is None:
        raise BenchmarkError(
            "render_benchmark needs the LabelSet these metrics were computed against. "
            "A metric without its label definition is uninterpretable: on this project "
            "DE-count and seed-enrichment rank the same compounds at rho = -0.145."
        )
    else:
        header = _label_header(
            label_set.strategy, label_set.unit, None, {"notes": list(label_set.notes)}
        )
    return "\n".join(header) + "\n\n" + ValidationReport.render(report)


def summarise(
    report: ValidationReport, label_set: LabelSet | None = None
) -> dict[str, Any]:
    """The JSON-shaped twin of `render_benchmark`, with the same refusal."""
    if isinstance(report, BenchmarkReport):
        if label_set is not None and label_set.strategy != report.label_strategy:
            raise BenchmarkError(
                f"report was computed against {report.label_strategy!r}, not "
                f"{label_set.strategy!r}"
            )
        return report.to_dict()
    if label_set is None:
        raise BenchmarkError(
            "summarise needs the LabelSet these metrics were computed against"
        )
    payload = report.to_dict()
    payload["labels"] = label_set.describe()
    return payload


# ---------------------------------------------------------------------------
# the run
# ---------------------------------------------------------------------------


def score_baselines(
    dataset: LabelledDataset,
    label_set: LabelSet,
    site_counts: Mapping[tuple[str, str], Mapping[str, int]],
    config: Config,
    near_match_counts: Mapping[tuple[str, str], Mapping[str, int]] | None = None,
    mismatch_positions: Mapping[tuple[str, str], Sequence[int] | None] | None = None,
    *,
    threshold: float | None = None,
    on_missing_pair: Literal["zero", "error", "skip"] = "zero",
    on_missing_guide: Literal["error", "zero"] = "error",
    split_types: Sequence[SplitType] = SPLIT_TYPES,
    n_folds: int | None = 5,
    test_fraction: float = 0.25,
    n_resamples: int = 2000,
    seed: int = 1734,
    strict_control: bool = True,
) -> BenchmarkReport:
    """Score the three Phase-2 baselines against a Phase-3 label set.

    The batch-only control is built with `baselines.build.build_batch_only`, which runs
    the full-dataset leakage audit, and then handed to `run_validation`, which refits it
    per fold and refuses to run without it (principle 2). Nothing here constructs the
    scorer list in a way that could omit it, and nothing passes a pre-filtered scorer
    list around the harness's check.

    `split_types` defaults to all three with `project` first. A project split cannot be
    formed for an instance whose `project_id` is None, and the harness would record
    that as an undefined metric and carry on -- leaving a report whose headline split is
    simply absent. That is too quiet, so it is checked here instead: either supply
    `project_id` on the compound records, or drop `"project"` from `split_types` and
    accept the weaker headline knowingly.
    """
    built = build_benchmark_inputs(
        dataset,
        label_set,
        site_counts,
        near_match_counts,
        mismatch_positions,
        threshold=threshold,
        on_missing_pair=on_missing_pair,
        on_missing_guide=on_missing_guide,
    )
    instances, labels = list(built.instances), list(built.labels)

    if "project" in split_types:
        orphan = [i for i in instances if i.project_id is None]
        if orphan:
            raise BenchmarkError(
                f"{len(orphan)} of {len(instances)} instance(s) have no project_id, so "
                "the project-disjoint headline split cannot be formed, e.g. compound "
                f"{orphan[0].compound_id!r}. Set CompoundRecord.project_id, or pass "
                "split_types=('compound', 'random_row') and state in the report that "
                "the headline split was unavailable. It is not defaulted to compound_id: "
                "that reports a compound split under the project split's name."
            )

    if len(set(labels)) < 2:
        raise BenchmarkError(
            f"every label is {labels[0]}. No ranking metric is defined on one class; "
            "change the threshold, or report the class balance instead of a metric."
        )

    control: BatchOnlyControl = build_batch_only(
        config, instances, labels, strict=strict_control
    )
    scorers = [*build_sequence_baselines(config), control]

    report = run_validation(
        scorers,
        instances,
        labels,
        split_types=split_types,
        n_folds=n_folds,
        test_fraction=test_fraction,
        recall_targets=config.baselines.recall_targets or DEFAULT_RECALL_TARGETS,
        n_resamples=n_resamples,
        seed=seed,
    )

    provenance = dict(built.provenance)
    provenance["instances"] = {
        "n": len(instances),
        "n_positive": built.n_positive,
        "positive_rate": built.positive_rate,
    }
    provenance["strict_control"] = strict_control
    if not strict_control:
        provenance.setdefault("notes", []).append(
            "the batch-only control was fitted with strict=False: its leakage audit was "
            "skipped, so a context feature may determine compound identity and the "
            "floor it reports may be too high."
        )

    return BenchmarkReport(
        headline=report.headline,
        undefined=report.undefined,
        power=report.power,
        splits=report.splits,
        scorers=report.scorers,
        inflation=report.inflation,
        label_strategy=built.label_strategy,
        label_unit=built.label_unit,
        label_threshold=built.label_threshold,
        label_provenance=provenance,
    )


__all__ = [
    "BINARY_STRATEGIES",
    "BROADCAST_WARNING",
    "NO_NEAR_MATCH_WARNING",
    "SITE_CLASSES",
    "BenchmarkError",
    "BenchmarkInputs",
    "BenchmarkReport",
    "build_benchmark_inputs",
    "build_instances",
    "experiment_context",
    "render_benchmark",
    "score_baselines",
    "summarise",
]

"""The measured dataset, and the integrity rules it is held to on construction.

`LabelledDataset` is what every label strategy consumes. Building one runs the checks
that cannot be deferred -- a dataset that violates them produces labels that look fine
and are wrong, so they are enforced at the boundary rather than reviewed later.

The two aggregations, kept apart on purpose
-------------------------------------------
§5 requires that "combining true replicates within one condition" stay a *separate*
operation from "averaging across conditions". They are not two settings of one knob:

* `combine_replicates()` collapses the replicate key (synthesis batch, technical
  repeat) **inside** a single (compound, condition). This is ordinary noise reduction
  and is on by default.

* Averaging across conditions has **no implementation here at all**. There is no
  function to call and no config value that enables it. A compound measured in two
  cell systems stays two labelled units, and `ConditionPolicy` only chooses between
  keeping them all (`stratify`) and restricting to a comparable band (`restrict`).
  §10 lists cross-condition averaging as an anti-pattern; the enforcement is that the
  code to do it does not exist.
"""

from __future__ import annotations

import statistics
from collections import defaultdict
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field, replace
from typing import Any, Literal

from sirna_ot.labels.records import (
    ChemistryConflictError,
    CompoundRecord,
    Condition,
    LabelError,
    Measurement,
    ReplicateConflictError,
    SequenceCollision,
    _outcome_vector,
)

#: Thresholds used *only* to decide whether two records "differ in outcome" during the
#: integrity check. Deliberately separate from the label thresholds: the integrity
#: question is "is this the same molecule?", not "is this compound promiscuous?", and
#: tying them together would make a threshold tweak silently change which datasets load.
INTEGRITY_LOG2FC = 0.5
INTEGRITY_PADJ = 0.05
#: A collision is only a conflict once disagreement exceeds what replicate noise
#: plausibly explains. Two measurements of one molecule disagree on a few transcripts;
#: two different molecules disagree on many.
INTEGRITY_DISAGREEMENT_RATE = 0.002

ConditionPolicyName = Literal["stratify", "restrict"]


@dataclass(frozen=True)
class DatasetIntegrity:
    """What the loader found while checking the dataset. Travels into the report."""

    sequence_collisions: tuple[SequenceCollision, dict[str, Any]] | tuple = ()
    resolved_by_chemistry: tuple[dict[str, Any], ...] = ()
    replicate_groups: int = 0
    conditions: tuple[str, ...] = ()
    dose_recorded: bool = False
    notes: tuple[str, ...] = ()

    def describe(self) -> dict[str, Any]:
        return {
            "sequence_collisions_resolved_by_chemistry": list(
                self.resolved_by_chemistry
            ),
            "replicate_groups_combined": self.replicate_groups,
            "conditions": list(self.conditions),
            "dose_recorded": self.dose_recorded,
            "notes": list(self.notes),
        }


@dataclass(frozen=True)
class LabelledDataset:
    """Compound records plus their measurements, checked on construction."""

    records: tuple[CompoundRecord, ...]
    measurements: tuple[Measurement, ...]
    source: str
    licence: str
    integrity: DatasetIntegrity = field(default_factory=DatasetIntegrity)
    #: True once `combine_replicates` has run, so a strategy can refuse to guess.
    replicates_combined: bool = False

    # -- construction ----------------------------------------------------------

    @classmethod
    def build(
        cls,
        records: Sequence[CompoundRecord],
        measurements: Sequence[Measurement],
        *,
        source: str,
        licence: str,
        notes: Sequence[str] = (),
    ) -> "LabelledDataset":
        """Build and validate. Raises rather than returning a questionable dataset."""
        if not records:
            raise LabelError("a labelled dataset needs at least one compound record")
        if not measurements:
            raise LabelError("a labelled dataset needs at least one measurement")

        by_id: dict[str, CompoundRecord] = {}
        for record in records:
            if record.compound_id in by_id:
                raise LabelError(
                    f"duplicate compound id {record.compound_id!r}. Compound ids must be "
                    "unique; if two syntheses share an id, give them distinct ids and "
                    "set `synthesis`."
                )
            by_id[record.compound_id] = record

        orphans = sorted({m.compound_id for m in measurements} - set(by_id))
        if orphans:
            raise LabelError(
                f"{len(orphans)} measurement(s) reference unknown compounds: "
                f"{orphans[:5]}{'...' if len(orphans) > 5 else ''}"
            )

        integrity = _check_integrity(records, measurements, by_id, notes=notes)
        return cls(
            records=tuple(records),
            measurements=tuple(measurements),
            source=source,
            licence=licence,
            integrity=integrity,
        )

    # -- accessors -------------------------------------------------------------

    @property
    def by_compound(self) -> dict[str, CompoundRecord]:
        return {record.compound_id: record for record in self.records}

    def conditions(self) -> list[Condition]:
        seen: dict[tuple[str, ...], Condition] = {}
        for measurement in self.measurements:
            seen.setdefault(measurement.condition.key, measurement.condition)
        return [seen[key] for key in sorted(seen)]

    def units(self) -> list[tuple[str, Condition]]:
        """The labelling units: (compound, condition) pairs, never compounds alone.

        This is where "dose and cell system are covariates, not nuisances" becomes
        structural. A strategy iterating `units()` cannot accidentally produce one
        label per compound across conditions, because the unit it is handed is a pair.
        """
        seen: dict[tuple[str, tuple[str, ...]], tuple[str, Condition]] = {}
        for measurement in self.measurements:
            key = (measurement.compound_id, measurement.condition.key)
            seen.setdefault(key, (measurement.compound_id, measurement.condition))
        return [seen[key] for key in sorted(seen)]

    def measurements_for(
        self, compound_id: str, condition: Condition
    ) -> list[Measurement]:
        key = condition.key
        return [
            m
            for m in self.measurements
            if m.compound_id == compound_id and m.condition.key == key
        ]

    def grouped(self) -> dict[tuple[str, tuple[str, ...]], list[Measurement]]:
        """All measurements, bucketed by labelling unit. One pass, for the strategies."""
        buckets: dict[tuple[str, tuple[str, ...]], list[Measurement]] = defaultdict(list)
        for measurement in self.measurements:
            buckets[(measurement.compound_id, measurement.condition.key)].append(
                measurement
            )
        return dict(buckets)

    def describe(self) -> dict[str, Any]:
        return {
            "source": self.source,
            "licence": self.licence,
            "n_compounds": len(self.records),
            "n_measurements": len(self.measurements),
            "n_conditions": len(self.conditions()),
            "n_units": len(self.units()),
            "n_projects": len(
                {r.project_id for r in self.records if r.project_id is not None}
            ),
            "replicates_combined": self.replicates_combined,
            "integrity": self.integrity.describe(),
        }

    # -- the one legitimate aggregation ----------------------------------------

    def combine_replicates(
        self, *, statistic: Literal["median", "mean"] = "median"
    ) -> "LabelledDataset":
        """Collapse the replicate key **within** one (compound, condition, transcript).

        This is the operation §5 calls "much simpler" and keeps distinct from averaging
        across conditions. It touches nothing but `Measurement.replicate`; the
        condition key is untouched, so no structure that explains variation is lost.

        p-values are combined by taking the **maximum**, not the mean: a transcript
        called significant in one replicate and not in another is not significant with
        confidence, and averaging p-values would manufacture significance that neither
        replicate supports.
        """
        if self.replicates_combined:
            return self

        buckets: dict[tuple[Any, ...], list[Measurement]] = defaultdict(list)
        for measurement in self.measurements:
            buckets[measurement.key].append(measurement)

        agg = statistics.median if statistic == "median" else statistics.fmean
        combined: list[Measurement] = []
        n_collapsed = 0
        for key in sorted(buckets, key=lambda k: (k[0], k[1], k[2])):
            group = buckets[key]
            if len(group) == 1:
                combined.append(replace(group[0], replicate=None))
                continue
            n_collapsed += 1
            first = group[0]
            combined.append(
                replace(
                    first,
                    log2fc=agg([m.log2fc for m in group]),
                    padj=max(m.padj for m in group),
                    baseline_expression=agg([m.baseline_expression for m in group]),
                    replicate=None,
                )
            )

        return replace(
            self,
            measurements=tuple(combined),
            replicates_combined=True,
            integrity=replace(
                self.integrity,
                replicate_groups=n_collapsed,
                notes=self.integrity.notes
                + (
                    f"combined {n_collapsed} replicate group(s) within conditions using "
                    f"{statistic} for effect size and max for padj; no cross-condition "
                    "aggregation was performed (§5)",
                ),
            ),
        )

    # -- condition handling ----------------------------------------------------

    def restrict_to(
        self, *, cell_systems: Sequence[str] | None = None, dose_band: tuple[float, float] | None = None
    ) -> "LabelledDataset":
        """Narrow to a comparable band. The alternative to stratifying -- never to averaging.

        Restricting *discards* measurements and says so. Averaging would keep them and
        destroy their structure. Only one of those is recoverable from the artefact.
        """
        kept = list(self.measurements)
        notes: list[str] = []
        if cell_systems is not None:
            allowed = set(cell_systems)
            before = len(kept)
            kept = [m for m in kept if m.condition.cell_system in allowed]
            notes.append(
                f"restricted to cell systems {sorted(allowed)}: "
                f"{before - len(kept)} of {before} measurements dropped"
            )
        if dose_band is not None:
            low, high = dose_band
            before = len(kept)
            missing = sum(1 for m in kept if m.condition.dose is None)
            if missing:
                raise LabelError(
                    f"a dose band was requested but {missing} measurement(s) record no "
                    "dose. Restricting on an unrecorded covariate would silently keep "
                    "or drop them on a coin flip; supply dose or drop the band."
                )
            kept = [m for m in kept if low <= m.condition.dose.value <= high]
            notes.append(
                f"restricted to dose band [{low}, {high}]: "
                f"{before - len(kept)} of {before} measurements dropped"
            )
        if not kept:
            raise LabelError("restriction removed every measurement")
        surviving = {m.compound_id for m in kept}
        return replace(
            self,
            measurements=tuple(kept),
            records=tuple(r for r in self.records if r.compound_id in surviving),
            integrity=replace(
                self.integrity, notes=self.integrity.notes + tuple(notes)
            ),
        )


def _check_integrity(
    records: Sequence[CompoundRecord],
    measurements: Sequence[Measurement],
    by_id: Mapping[str, CompoundRecord],
    *,
    notes: Sequence[str] = (),
) -> DatasetIntegrity:
    """Run the load-time refusals. See `ChemistryConflictError` for why they are fatal."""
    per_unit: dict[tuple[str, tuple[str, ...]], list[Measurement]] = defaultdict(list)
    for measurement in measurements:
        per_unit[(measurement.compound_id, measurement.condition.key)].append(
            measurement
        )

    # Group compounds by raw sequence. A group of one is the ordinary case.
    by_sequence: dict[str, list[CompoundRecord]] = defaultdict(list)
    for record in records:
        by_sequence[record.sequence_key].append(record)

    resolved: list[dict[str, Any]] = []
    for sequence, group in sorted(by_sequence.items()):
        if len(group) < 2:
            continue
        # Compare only within a shared condition: two records measured in different
        # cell systems are *expected* to differ, and that difference says nothing about
        # whether they are the same molecule.
        for left, right in _pairs(group):
            shared = _shared_conditions(left, right, per_unit)
            for condition_key in shared:
                a = _outcome_vector(
                    per_unit[(left.compound_id, condition_key)],
                    INTEGRITY_LOG2FC,
                    INTEGRITY_PADJ,
                )
                b = _outcome_vector(
                    per_unit[(right.compound_id, condition_key)],
                    INTEGRITY_LOG2FC,
                    INTEGRITY_PADJ,
                )
                common = sorted(set(a) & set(b))
                if not common:
                    continue
                disagreements = sum(1 for t in common if a[t] != b[t])
                rate = disagreements / len(common)
                if rate <= INTEGRITY_DISAGREEMENT_RATE:
                    continue  # within replicate noise; not evidence of two molecules

                both_recorded = (
                    left.chemistry.is_recorded and right.chemistry.is_recorded
                )
                if not both_recorded:
                    raise ChemistryConflictError(
                        f"compounds {left.compound_id!r} and {right.compound_id!r} share "
                        f"the guide sequence {sequence!r} and disagree on "
                        f"{disagreements}/{len(common)} transcripts "
                        f"({rate:.2%}) in condition {'|'.join(condition_key)}, but "
                        f"chemistry is not recorded for "
                        f"{left.compound_id if not left.chemistry.is_recorded else right.compound_id!r}.\n"
                        "A single GNA nucleotide at antisense position 7 can abolish "
                        "off-target effects while potency is maintained (Egli, Schlegel "
                        "& Manoharan, RNA 29(4):402-414, 2023), so two records with the "
                        "same 21-mer may legitimately carry opposite labels -- but only "
                        "chemistry can say whether that is what happened here. Without "
                        "it these rows cannot be distinguished from a data error, and "
                        "merging or keeping both would each be a guess.\n"
                        "Fix: record chemistry on both compounds, or drop one with a "
                        "stated reason."
                    )

                if left.identity_key == right.identity_key:
                    raise ReplicateConflictError(
                        f"compounds {left.compound_id!r} and {right.compound_id!r} are "
                        f"identical in sequence, chemistry and format, and were measured "
                        f"in the same condition {'|'.join(condition_key)}, yet disagree "
                        f"on {disagreements}/{len(common)} transcripts ({rate:.2%}). "
                        "Chemistry cannot explain this. Either they are replicates and "
                        "should share a compound id with distinct `synthesis` values, or "
                        "a key was lost upstream."
                    )

                resolved.append(
                    {
                        "guide": sequence,
                        "compounds": [left.compound_id, right.compound_id],
                        "condition": "|".join(condition_key),
                        "chemistries": [
                            left.chemistry.key,
                            right.chemistry.key,
                        ],
                        "formats": [left.format, right.format],
                        "transcripts_compared": len(common),
                        "label_disagreements": disagreements,
                        "disagreement_rate": rate,
                    }
                )

    conditions = sorted({"|".join(m.condition.key) for m in measurements})
    dose_recorded = all(m.condition.dose is not None for m in measurements)
    extra_notes = list(notes)
    if not dose_recorded:
        recorded = sum(1 for m in measurements if m.condition.dose is not None)
        extra_notes.append(
            f"dose is recorded for {recorded}/{len(measurements)} measurements. "
            "Off-target burden is steeply dose-dependent (§5); a dataset without dose "
            "cannot support a dose-conditioned claim, and the label config will refuse "
            "to assert one."
        )
    if resolved:
        extra_notes.append(
            f"{len(resolved)} sequence collision(s) were resolved by chemistry: the same "
            "guide sequence carried different labels under different chemistry. These "
            "rows are retained as distinct molecules, which is the point of keying "
            "identity on chemistry rather than on sequence."
        )

    return DatasetIntegrity(
        resolved_by_chemistry=tuple(resolved),
        conditions=tuple(conditions),
        dose_recorded=dose_recorded,
        notes=tuple(extra_notes),
    )


def _pairs(items: Sequence[CompoundRecord]):
    for i in range(len(items)):
        for j in range(i + 1, len(items)):
            yield items[i], items[j]


def _shared_conditions(
    left: CompoundRecord,
    right: CompoundRecord,
    per_unit: Mapping[tuple[str, tuple[str, ...]], list[Measurement]],
) -> list[tuple[str, ...]]:
    left_keys = {key[1] for key in per_unit if key[0] == left.compound_id}
    right_keys = {key[1] for key in per_unit if key[0] == right.compound_id}
    return sorted(left_keys & right_keys)

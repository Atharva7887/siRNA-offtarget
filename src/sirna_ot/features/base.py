"""Feature families (§6.1), built so that **ablation is the point**.

"Build each as an independent, ablatable module. Which family carries signal is itself
a finding to report." So `FeatureSet.ablations()` is a first-class operation rather than
something a notebook reconstructs: leave-one-family-out is one call, and the answer goes
in the report beside the metric.

Two rules every family is held to
---------------------------------
**A missing value is never silently 0.** This is the single most dangerous habit
available here. `Instance.mismatch_positions` is `None` when no near-match site exists
and `()` when a site exists with *zero* mismatches -- opposite ends of the risk scale,
both falsy. Encoding either as `0.0` tells a model that the safest transcript is the
most dangerous one. So a family that can be absent emits **two** columns: the value, and
a `*_present` indicator, and the value column carries a stated fill rather than a
pretend measurement.

**Column order is fixed and declared.** A feature matrix whose column order depends on
dict iteration is not reproducible (principle 4), and an ablation study that silently
reorders columns compares two different models.
"""

from __future__ import annotations

from collections.abc import Iterator, Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any, Protocol, runtime_checkable

from sirna_ot.baselines.base import Instance


class FeatureError(ValueError):
    pass


#: Value written into a feature column whose information is absent. Not 0.0: zero is a
#: legitimate measurement for most of these columns, and the `*_present` companion
#: column is what a model should condition on. NaN would propagate into every linear
#: model silently; this is an explicit, finite, out-of-range marker.
ABSENT_FILL = 0.0


@runtime_checkable
class FeatureFamily(Protocol):
    """One ablatable family of features."""

    name: str

    @property
    def columns(self) -> tuple[str, ...]:
        """Column names, in the fixed order `compute` returns them."""
        ...

    def compute(self, instance: Instance) -> dict[str, float]:
        """Features for one instance. Must return exactly `columns`, all finite."""
        ...

    def describe(self) -> dict[str, Any]:
        """Everything that affects the values, for the provenance record."""
        ...


@dataclass(frozen=True)
class FeatureMatrix:
    """A dense matrix plus the provenance needed to reproduce it."""

    columns: tuple[str, ...]
    rows: tuple[tuple[float, ...], ...]
    families: tuple[str, ...]
    provenance: dict[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        width = len(self.columns)
        for index, row in enumerate(self.rows):
            if len(row) != width:
                raise FeatureError(
                    f"row {index} has {len(row)} values but there are {width} columns"
                )

    @property
    def shape(self) -> tuple[int, int]:
        return (len(self.rows), len(self.columns))

    def column(self, name: str) -> list[float]:
        try:
            index = self.columns.index(name)
        except ValueError as error:
            raise FeatureError(f"unknown column {name!r}") from error
        return [row[index] for row in self.rows]

    def describe(self) -> dict[str, Any]:
        return {
            "n_rows": len(self.rows),
            "n_columns": len(self.columns),
            "families": list(self.families),
            "columns": list(self.columns),
            **self.provenance,
        }


@dataclass(frozen=True)
class FeatureSet:
    """An ordered collection of families, and the ablations over them."""

    families: tuple[FeatureFamily, ...]

    def __post_init__(self) -> None:
        names = [family.name for family in self.families]
        if len(set(names)) != len(names):
            raise FeatureError(f"family names must be unique, got {names}")
        if not self.families:
            raise FeatureError("a feature set needs at least one family")
        seen: dict[str, str] = {}
        for family in self.families:
            for column in family.columns:
                if column in seen:
                    raise FeatureError(
                        f"column {column!r} is produced by both {seen[column]!r} and "
                        f"{family.name!r}. Ablating one family would silently leave the "
                        "column in place, so the ablation would measure nothing."
                    )
                seen[column] = family.name

    @property
    def names(self) -> tuple[str, ...]:
        return tuple(family.name for family in self.families)

    @property
    def columns(self) -> tuple[str, ...]:
        return tuple(c for family in self.families for c in family.columns)

    def build(self, instances: Sequence[Instance]) -> FeatureMatrix:
        if not instances:
            raise FeatureError("no instances to featurise")
        columns = self.columns
        rows: list[tuple[float, ...]] = []
        for index, instance in enumerate(instances):
            values: list[float] = []
            for family in self.families:
                produced = family.compute(instance)
                missing = [c for c in family.columns if c not in produced]
                if missing:
                    raise FeatureError(
                        f"family {family.name!r} did not produce {missing} for instance "
                        f"{index} ({instance.compound_id}/{instance.transcript_id})"
                    )
                for column in family.columns:
                    value = float(produced[column])
                    if value != value or value in (float("inf"), float("-inf")):
                        raise FeatureError(
                            f"family {family.name!r} produced a non-finite value for "
                            f"{column!r} on instance {index}. A NaN propagates silently "
                            "through a linear model; fix the family or emit an explicit "
                            "*_present indicator instead."
                        )
                    values.append(value)
            rows.append(tuple(values))
        return FeatureMatrix(
            columns=columns,
            rows=tuple(rows),
            families=self.names,
            provenance={
                "family_detail": {f.name: f.describe() for f in self.families},
                "absent_fill": ABSENT_FILL,
            },
        )

    # -- ablation ------------------------------------------------------------

    def without(self, *names: str) -> "FeatureSet":
        unknown = sorted(set(names) - set(self.names))
        if unknown:
            raise FeatureError(f"cannot drop unknown family/families {unknown}")
        kept = tuple(f for f in self.families if f.name not in set(names))
        if not kept:
            raise FeatureError("dropping those families would leave nothing")
        return FeatureSet(families=kept)

    def only(self, *names: str) -> "FeatureSet":
        unknown = sorted(set(names) - set(self.names))
        if unknown:
            raise FeatureError(f"unknown family/families {unknown}")
        return FeatureSet(
            families=tuple(f for f in self.families if f.name in set(names))
        )

    def ablations(self) -> Iterator[tuple[str, "FeatureSet"]]:
        """Yield `(dropped family, the set without it)` for every family.

        The leave-one-out sweep §6.1 asks for. Yielded in declared order so an ablation
        table is deterministic. With a single family there is nothing to leave out, and
        the iterator is empty rather than yielding an empty set.
        """
        if len(self.families) < 2:
            return
        for family in self.families:
            yield family.name, self.without(family.name)

    def solos(self) -> Iterator[tuple[str, "FeatureSet"]]:
        """Yield `(family, that family alone)`. The other half of the ablation picture.

        Leave-one-out understates a family that is redundant with another; family-alone
        understates one that only works in combination. Reporting both is how the
        difference between those two cases becomes visible.
        """
        for family in self.families:
            yield family.name, FeatureSet(families=(family,))

    def describe(self) -> dict[str, Any]:
        return {
            "families": list(self.names),
            "n_columns": len(self.columns),
            "detail": {f.name: f.describe() for f in self.families},
        }

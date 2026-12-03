"""A `FeatureSet` + model, wrapped as a `Scorer` the §6.3 harness can refit per fold.

This is what makes an ablation honest. The harness detects `Fittable` and calls `refit`
with the training rows of each fold, so the model *and* its standardisation statistics
are rebuilt from scratch every time. Fitting once outside the loop and scoring each fold
would include the test rows in training — which is precisely the inflation the harness
exists to measure, arriving by the back door.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field
from typing import Any

from sirna_ot.baselines.base import Instance
from sirna_ot.features.base import FeatureSet
from sirna_ot.models.linear import LogisticRegression


@dataclass
class FeatureScorer:
    """Score instances with a model fitted on a declared feature set."""

    feature_set: FeatureSet
    name: str = "linear_features"
    l2: float = 1.0
    iterations: int = 500
    learning_rate: float = 0.5
    model: LogisticRegression | None = field(default=None, repr=False)

    def _matrix(self, instances: Sequence[Instance]) -> list[tuple[float, ...]]:
        return list(self.feature_set.build(instances).rows)

    def refit(
        self, instances: Sequence[Instance], labels: Sequence[int]
    ) -> "FeatureScorer":
        """Return a NEW scorer fitted on these rows, leaving this one untouched.

        The harness reuses the same object across folds, so mutating in place would let
        fold 2 inherit fold 1's coefficients — silently, since nothing would error.
        """
        model = LogisticRegression(
            l2=self.l2,
            learning_rate=self.learning_rate,
            iterations=self.iterations,
        ).fit(self._matrix(instances), labels)
        return FeatureScorer(
            feature_set=self.feature_set,
            name=self.name,
            l2=self.l2,
            iterations=self.iterations,
            learning_rate=self.learning_rate,
            model=model,
        )

    def score(self, instances: Sequence[Instance]) -> list[float]:
        if self.model is None:
            raise ValueError(
                f"{self.name} has no fitted model. The harness refits per fold via "
                "refit(); scoring an unfitted scorer is a programming error."
            )
        return [float(value) for value in self.model.predict_proba(self._matrix(instances))]

    def describe(self) -> dict[str, Any]:
        described: dict[str, Any] = {
            "scorer": self.name,
            "features": self.feature_set.describe(),
            "refit_per_fold": True,
        }
        if self.model is not None:
            described["model"] = self.model.describe()
            coefficients = self.model.coefficients
            if coefficients is not None:
                described["coefficients"] = {
                    column: float(value)
                    for column, value in zip(self.feature_set.columns, coefficients)
                }
        return described


# --------------------------------------------------------------------------- #
# Precomputed variant — what makes an ablation affordable
# --------------------------------------------------------------------------- #


class PrecomputeError(ValueError):
    pass


@dataclass
class PrecomputedFeatures:
    """Build the feature matrix once; let every variant take a column subset.

    An ablation refits k variants across f folds, and the harness fits and then scores,
    so a naive implementation calls `FeatureSet.build` 2*k*f times over the same rows.
    The features never change between those calls -- only which columns are used -- so
    the matrix is built once here and each variant selects columns by index.

    Rows are addressed by a content key rather than by position, because the harness
    hands each fold a *subset* of the instance list and the scorer only ever sees that
    subset. The key must therefore identify an instance uniquely; `build` verifies that
    and refuses rather than silently scoring one row with another's features.
    """

    columns: tuple[str, ...]
    matrix: Any  # numpy array, kept untyped so numpy stays an implementation detail
    index: dict[tuple, int]

    @staticmethod
    def key_for(instance: Instance) -> tuple:
        return (
            instance.compound_id,
            instance.transcript_id,
            tuple(sorted(instance.context.items())),
        )

    @classmethod
    def build(
        cls, feature_set: FeatureSet, instances: Sequence[Instance]
    ) -> "PrecomputedFeatures":
        import numpy as np

        matrix = feature_set.build(instances)
        index: dict[tuple, int] = {}
        for position, instance in enumerate(instances):
            key = cls.key_for(instance)
            if key in index:
                raise PrecomputeError(
                    "two instances share the key "
                    f"{key!r}. Features would be looked up from the wrong row, so the "
                    "ablation would compare rows that are not the ones being scored."
                )
            index[key] = position
        return cls(
            columns=matrix.columns,
            matrix=np.asarray(matrix.rows, dtype=float),
            index=index,
        )

    def column_indices(self, columns: Sequence[str]) -> list[int]:
        missing = [c for c in columns if c not in self.columns]
        if missing:
            raise PrecomputeError(f"columns not in the precomputed matrix: {missing}")
        lookup = {name: position for position, name in enumerate(self.columns)}
        return [lookup[c] for c in columns]

    def rows_for(self, instances: Sequence[Instance], column_indices: Sequence[int]):
        import numpy as np

        try:
            positions = [self.index[self.key_for(i)] for i in instances]
        except KeyError as error:
            raise PrecomputeError(
                f"instance {error.args[0]!r} was not in the precomputed set"
            ) from error
        return self.matrix[np.ix_(positions, list(column_indices))]


@dataclass
class PrecomputedScorer:
    """`FeatureScorer` over a precomputed matrix. Same contract, far cheaper."""

    precomputed: PrecomputedFeatures
    columns: tuple[str, ...]
    name: str = "linear_precomputed"
    l2: float = 1.0
    iterations: int = 500
    learning_rate: float = 0.5
    model: LogisticRegression | None = field(default=None, repr=False)

    def _rows(self, instances: Sequence[Instance]):
        return self.precomputed.rows_for(
            instances, self.precomputed.column_indices(self.columns)
        )

    def refit(
        self, instances: Sequence[Instance], labels: Sequence[int]
    ) -> "PrecomputedScorer":
        model = LogisticRegression(
            l2=self.l2,
            learning_rate=self.learning_rate,
            iterations=self.iterations,
        ).fit(self._rows(instances), labels)
        return PrecomputedScorer(
            precomputed=self.precomputed,
            columns=self.columns,
            name=self.name,
            l2=self.l2,
            iterations=self.iterations,
            learning_rate=self.learning_rate,
            model=model,
        )

    def score(self, instances: Sequence[Instance]) -> list[float]:
        if self.model is None:
            raise ValueError(f"{self.name} has no fitted model; the harness refits per fold")
        return [float(v) for v in self.model.predict_proba(self._rows(instances))]

    def describe(self) -> dict[str, Any]:
        described: dict[str, Any] = {
            "scorer": self.name,
            "n_columns": len(self.columns),
            "columns": list(self.columns),
            "refit_per_fold": True,
            "precomputed": True,
        }
        if self.model is not None:
            described["model"] = self.model.describe()
            if self.model.coefficients is not None:
                described["coefficients"] = {
                    column: float(value)
                    for column, value in zip(self.columns, self.model.coefficients)
                }
        return described

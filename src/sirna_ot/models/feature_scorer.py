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

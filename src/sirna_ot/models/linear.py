"""L2-regularised logistic regression (§6.2 step 3), in numpy.

Written rather than imported. scikit-learn is not in §7's dependency list, and the build
prompt requires asking before adding one; beyond that, a fixed-iteration solver we
control is easier to hold to principle 4 (byte-identical reproducibility) than a library
whose solver tolerances and threading can shift between versions.

It is deliberately the simplest model that §6.2 asks for. At a few hundred compounds
capacity is never the constraint — evidence is — and an interpretable linear model is
also the one that can be explained to a regulator.

The leak this class is built to avoid
-------------------------------------
**Standardisation statistics are fitted on the training rows only.** Computing column
means and standard deviations over the whole dataset before splitting is one of the
quietest ways to inflate a validation number: every test row has already contributed to
the scaling the model sees. `fit` records the statistics; `predict` applies them
unchanged.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field
from typing import Any

import numpy as np


class ModelError(ValueError):
    pass


@dataclass
class LogisticRegression:
    """Binary logistic regression with an L2 penalty, solved by gradient descent.

    Deterministic: no random initialisation, no shuffling, a fixed iteration count. The
    same inputs give the same coefficients on every run and every machine.
    """

    l2: float = 1.0
    learning_rate: float = 0.5
    iterations: int = 500
    #: Columns with (near) zero variance in training carry no information and would
    #: divide by ~0 when standardised. They are zeroed instead of dropped so the
    #: coefficient vector stays aligned with the declared column order.
    variance_floor: float = 1e-8

    coefficients: np.ndarray | None = field(default=None, repr=False)
    intercept: float = 0.0
    mean_: np.ndarray | None = field(default=None, repr=False)
    scale_: np.ndarray | None = field(default=None, repr=False)
    n_train: int = 0

    # -- internals -------------------------------------------------------- #

    @staticmethod
    def _sigmoid(z: np.ndarray) -> np.ndarray:
        # Branchless-stable form: avoids overflow for large |z| in either direction.
        out = np.empty_like(z)
        positive = z >= 0
        out[positive] = 1.0 / (1.0 + np.exp(-z[positive]))
        exp_z = np.exp(z[~positive])
        out[~positive] = exp_z / (1.0 + exp_z)
        return out

    def _standardise(self, X: np.ndarray) -> np.ndarray:
        return (X - self.mean_) / self.scale_

    # -- public ----------------------------------------------------------- #

    def fit(self, X: Sequence[Sequence[float]], y: Sequence[int]) -> "LogisticRegression":
        features = np.asarray(X, dtype=float)
        target = np.asarray(y, dtype=float)
        if features.ndim != 2:
            raise ModelError(f"expected a 2-D feature matrix, got shape {features.shape}")
        if features.shape[0] != target.shape[0]:
            raise ModelError(
                f"{features.shape[0]} rows but {target.shape[0]} labels"
            )
        if features.shape[0] == 0:
            raise ModelError("cannot fit on an empty training set")

        # Training-only statistics. See the class docstring.
        self.mean_ = features.mean(axis=0)
        scale = features.std(axis=0)
        scale[scale < self.variance_floor] = 1.0
        self.scale_ = scale

        Z = self._standardise(features)
        n, d = Z.shape
        weights = np.zeros(d, dtype=float)
        bias = 0.0

        for _ in range(self.iterations):
            predictions = self._sigmoid(Z @ weights + bias)
            residual = predictions - target
            grad_w = (Z.T @ residual) / n + self.l2 * weights / n
            grad_b = residual.mean()
            weights -= self.learning_rate * grad_w
            bias -= self.learning_rate * grad_b

        self.coefficients = weights
        self.intercept = float(bias)
        self.n_train = n
        return self

    def predict_proba(self, X: Sequence[Sequence[float]]) -> np.ndarray:
        if self.coefficients is None or self.mean_ is None:
            raise ModelError("predict_proba called before fit")
        features = np.asarray(X, dtype=float)
        if features.shape[1] != self.coefficients.shape[0]:
            raise ModelError(
                f"model was fitted on {self.coefficients.shape[0]} columns but was "
                f"given {features.shape[1]}. An ablation must refit, not reuse."
            )
        return self._sigmoid(self._standardise(features) @ self.coefficients + self.intercept)

    def describe(self) -> dict[str, Any]:
        return {
            "model": "logistic regression (L2, gradient descent)",
            "l2": self.l2,
            "learning_rate": self.learning_rate,
            "iterations": self.iterations,
            "n_train": self.n_train,
            "deterministic": True,
        }

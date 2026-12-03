"""Splits that respect the nesting of the data (§6.3, principle 1).

Three split types, reported in a fixed order of trust:

* **project** -- the headline. Compounds in one programme share target, chemistry
  series and sequence space, so a compound split still leaks across them.
* **compound** -- reported alongside. Honest, but optimistic relative to project.
* **random_row** -- reported **only to illustrate inflation**. A (compound, transcript)
  row is not a sample: the same compound appears in thousands of rows, so a random split
  puts the same compound on both sides. The gap between this and the project number is
  the quantity worth showing a reviewer.

Everything here is deterministic: groups are sorted before shuffling, so a given seed
always yields the same folds regardless of input order or dict iteration.
"""

from __future__ import annotations

import random
from collections.abc import Sequence
from dataclasses import dataclass
from typing import Literal

from sirna_ot.baselines.base import Instance

SplitType = Literal["project", "compound", "random_row"]

#: Trust order. The headline is first; `random_row` is diagnostic only.
SPLIT_TYPES: tuple[SplitType, ...] = ("project", "compound", "random_row")

RANDOM_ROW_WARNING = (
    "random_row splits put the same compound in train and test; the number is inflated "
    "and is reported only to quantify that inflation. Never quote it as performance."
)


class SplitError(ValueError):
    pass


def group_key(instance: Instance, split_type: SplitType) -> str:
    """The unit a split must keep whole."""
    if split_type == "project":
        if instance.project_id is None:
            raise SplitError(
                f"project-disjoint split requested but instance "
                f"{instance.compound_id}/{instance.transcript_id} has no project_id. "
                "Falling back to compound would silently inflate the headline metric, "
                "so this is an error rather than a default."
            )
        return instance.project_id
    if split_type == "compound":
        return instance.compound_id
    if split_type == "random_row":
        return f"{instance.compound_id}\x00{instance.transcript_id}"
    raise SplitError(f"unknown split type {split_type!r}; expected one of {SPLIT_TYPES}")


@dataclass(frozen=True)
class Split:
    """One train/test partition, carrying the facts needed to report it honestly."""

    split_type: SplitType
    train: tuple[int, ...]
    test: tuple[int, ...]
    n_train_groups: int
    n_test_groups: int
    seed: int
    fold: int = 0
    n_folds: int = 1

    @property
    def is_diagnostic_only(self) -> bool:
        return self.split_type == "random_row"

    @property
    def label(self) -> str:
        if self.n_folds > 1:
            return f"{self.split_type}-disjoint fold {self.fold + 1}/{self.n_folds}"
        return f"{self.split_type}-disjoint holdout"

    def describe(self) -> dict[str, object]:
        payload: dict[str, object] = {
            "split_type": self.split_type,
            "label": self.label,
            "n_train": len(self.train),
            "n_test": len(self.test),
            "n_train_groups": self.n_train_groups,
            "n_test_groups": self.n_test_groups,
            "seed": self.seed,
            "fold": self.fold,
            "n_folds": self.n_folds,
        }
        if self.is_diagnostic_only:
            payload["warning"] = RANDOM_ROW_WARNING
        return payload


def _grouped(instances: Sequence[Instance], split_type: SplitType) -> dict[str, list[int]]:
    groups: dict[str, list[int]] = {}
    for index, instance in enumerate(instances):
        groups.setdefault(group_key(instance, split_type), []).append(index)
    return groups


def assert_disjoint(
    instances: Sequence[Instance], split: Split, split_type: SplitType | None = None
) -> None:
    """Verify a split really is disjoint at the claimed level.

    Called by the harness on every split before any metric is computed. A split that
    claims to be project-disjoint but is not would make every number downstream wrong
    in the flattering direction, so it is checked rather than trusted.
    """
    effective = split_type or split.split_type
    train_groups = {group_key(instances[i], effective) for i in split.train}
    test_groups = {group_key(instances[i], effective) for i in split.test}
    overlap = train_groups & test_groups
    if overlap:
        raise SplitError(
            f"{effective}-disjoint split is not disjoint: {len(overlap)} shared "
            f"group(s), e.g. {sorted(overlap)[:5]}"
        )


def holdout(
    instances: Sequence[Instance],
    split_type: SplitType,
    *,
    test_fraction: float = 0.25,
    seed: int = 1734,
) -> Split:
    """A single train/test partition, whole groups assigned to one side."""
    if not 0.0 < test_fraction < 1.0:
        raise SplitError(f"test_fraction must be in (0, 1), got {test_fraction}")
    groups = _grouped(instances, split_type)
    keys = sorted(groups)  # sort first: determinism must not depend on input order
    if len(keys) < 2:
        raise SplitError(
            f"need at least 2 {split_type} groups to split, got {len(keys)}"
        )
    rng = random.Random(seed)
    rng.shuffle(keys)
    n_test = max(1, round(len(keys) * test_fraction))
    n_test = min(n_test, len(keys) - 1)  # never leave train empty
    test_keys = set(keys[:n_test])

    train_idx = [i for key in keys[n_test:] for i in groups[key]]
    test_idx = [i for key in keys[:n_test] for i in groups[key]]
    split = Split(
        split_type=split_type,
        train=tuple(sorted(train_idx)),
        test=tuple(sorted(test_idx)),
        n_train_groups=len(keys) - n_test,
        n_test_groups=len(test_keys),
        seed=seed,
    )
    assert_disjoint(instances, split)
    return split


def k_fold(
    instances: Sequence[Instance],
    split_type: SplitType,
    *,
    n_folds: int = 5,
    seed: int = 1734,
) -> list[Split]:
    """Grouped k-fold. Whole groups go to one fold; folds are balanced by group count."""
    if n_folds < 2:
        raise SplitError(f"n_folds must be at least 2, got {n_folds}")
    groups = _grouped(instances, split_type)
    keys = sorted(groups)
    if len(keys) < n_folds:
        raise SplitError(
            f"cannot make {n_folds} folds from {len(keys)} {split_type} group(s). "
            "Reduce n_folds or acknowledge the data is too small to cross-validate."
        )
    rng = random.Random(seed)
    rng.shuffle(keys)

    buckets: list[list[str]] = [[] for _ in range(n_folds)]
    for position, key in enumerate(keys):
        buckets[position % n_folds].append(key)

    splits = []
    for fold, held in enumerate(buckets):
        held_set = set(held)
        test_idx = [i for key in held for i in groups[key]]
        train_idx = [
            i for key in keys if key not in held_set for i in groups[key]
        ]
        split = Split(
            split_type=split_type,
            train=tuple(sorted(train_idx)),
            test=tuple(sorted(test_idx)),
            n_train_groups=len(keys) - len(held),
            n_test_groups=len(held),
            seed=seed,
            fold=fold,
            n_folds=n_folds,
        )
        assert_disjoint(instances, split)
        splits.append(split)
    return splits


@dataclass(frozen=True)
class NestedSplit:
    """One outer fold, with its inner folds for hyperparameter selection.

    Nesting exists so model selection cannot see the outer test set. Selecting
    hyperparameters on the same data that produces the headline number is the single
    most common way a reported metric becomes fiction, and it is invisible in the output.
    """

    outer: Split
    inner: tuple[Split, ...]

    @property
    def split_type(self) -> SplitType:
        return self.outer.split_type

    def describe(self) -> dict[str, object]:
        return {
            "outer": self.outer.describe(),
            "n_inner_folds": len(self.inner),
            "inner": [split.describe() for split in self.inner],
        }


def nested_cv(
    instances: Sequence[Instance],
    split_type: SplitType,
    *,
    outer_folds: int = 5,
    inner_folds: int = 3,
    seed: int = 1734,
) -> list[NestedSplit]:
    """Grouped nested cross-validation.

    The inner folds are built from the outer *training* indices only, and re-checked
    for disjointness against the outer test set.
    """
    nested = []
    for outer in k_fold(instances, split_type, n_folds=outer_folds, seed=seed):
        train_instances = [instances[i] for i in outer.train]
        inner_splits = k_fold(
            train_instances, split_type, n_folds=inner_folds, seed=seed + outer.fold + 1
        )
        # Re-express inner indices in the ORIGINAL index space. Leaving them relative
        # to the training subset is an easy and silent off-by-everything error.
        remapped = []
        for inner in inner_splits:
            remapped.append(
                Split(
                    split_type=inner.split_type,
                    train=tuple(outer.train[i] for i in inner.train),
                    test=tuple(outer.train[i] for i in inner.test),
                    n_train_groups=inner.n_train_groups,
                    n_test_groups=inner.n_test_groups,
                    seed=inner.seed,
                    fold=inner.fold,
                    n_folds=inner.n_folds,
                )
            )
        outer_test_groups = {
            group_key(instances[i], split_type) for i in outer.test
        }
        for inner in remapped:
            assert_disjoint(instances, inner)
            inner_groups = {
                group_key(instances[i], split_type)
                for i in (*inner.train, *inner.test)
            }
            leaked = inner_groups & outer_test_groups
            if leaked:
                raise SplitError(
                    f"inner fold sees outer test group(s) {sorted(leaked)[:5]}; "
                    "hyperparameter selection would leak into the headline metric"
                )
        nested.append(NestedSplit(outer=outer, inner=tuple(remapped)))
    return nested

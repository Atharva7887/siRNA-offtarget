"""Validation harness (section 6.3) -- built before the first model.

The rule the whole package exists to enforce: **no headline metric without a confidence
interval and a stated split type.** `HeadlineMetric` refuses to be constructed otherwise.
"""

from sirna_ot.validation.bootstrap import Interval, cluster_bootstrap
from sirna_ot.validation.calibration import (
    Calibration,
    CalibrationError,
    reliability_diagram,
)
from sirna_ot.validation.harness import (
    HarnessError,
    HeadlineMetric,
    ValidationReport,
    evaluate_split,
    run_validation,
)
from sirna_ot.validation.lockfile import (
    HeldOutLock,
    HeldOutLockError,
    default_lock_path,
    fingerprint,
)
from sirna_ot.validation.splits import (
    SPLIT_TYPES,
    NestedSplit,
    Split,
    SplitError,
    SplitType,
    assert_disjoint,
    holdout,
    k_fold,
    nested_cv,
)

__all__ = [
    "SPLIT_TYPES",
    "Calibration",
    "CalibrationError",
    "HarnessError",
    "HeadlineMetric",
    "HeldOutLock",
    "HeldOutLockError",
    "Interval",
    "NestedSplit",
    "Split",
    "SplitError",
    "SplitType",
    "ValidationReport",
    "assert_disjoint",
    "cluster_bootstrap",
    "default_lock_path",
    "evaluate_split",
    "fingerprint",
    "holdout",
    "k_fold",
    "nested_cv",
    "reliability_diagram",
    "run_validation",
]

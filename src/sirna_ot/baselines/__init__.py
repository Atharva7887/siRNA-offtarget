"""Phase-2 baselines (§4).

Three scorers, one metric object:

* `sidirect`  -- seed-duplex Tm plus the >=2-mismatch specificity criterion.
* `sispotr`   -- POTS, a weighted sum of seed-complement site counts.
* `batch_only`-- the mandatory negative control, which knows nothing about the compound.

Any learned model added later must beat all three on the same split, reported in the
same `MetricResult` shape, with the batch-only control present. `evaluate_all` enforces
the last part.
"""

from sirna_ot.baselines.base import (
    Instance,
    Scorer,
    evaluate_all,
    evaluate_scorer,
    score_instances,
)
from sirna_ot.baselines.batch_only import (
    BatchOnlyControl,
    ControlLeakError,
    audit_context_leakage,
    interpret,
)
from sirna_ot.baselines.metrics import (
    MetricResult,
    auroc,
    average_precision,
    evaluate,
    retention_at_recall,
)
from sirna_ot.baselines.sidirect import (
    SeedTmRule,
    SiDirectConfig,
    SiDirectRule,
    seed_melting_temperature,
)
from sirna_ot.baselines.sispotr import (
    PUBLISHED_POTS_WEIGHTS,
    PotsRule,
    PotsWeights,
    compound_pots,
    pots_score,
)

__all__ = [
    "PUBLISHED_POTS_WEIGHTS",
    "BatchOnlyControl",
    "ControlLeakError",
    "Instance",
    "MetricResult",
    "PotsRule",
    "PotsWeights",
    "Scorer",
    "SeedTmRule",
    "SiDirectConfig",
    "SiDirectRule",
    "audit_context_leakage",
    "auroc",
    "average_precision",
    "compound_pots",
    "evaluate",
    "evaluate_all",
    "evaluate_scorer",
    "interpret",
    "pots_score",
    "retention_at_recall",
    "score_instances",
    "seed_melting_temperature",
    "sidirect",
    "sispotr",
]

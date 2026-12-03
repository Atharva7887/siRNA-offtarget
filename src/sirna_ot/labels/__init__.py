"""Phase 3 -- Level-2 label construction (§5).

Four label strategies behind one interface, with every decision that changes the
problem exposed as config rather than inherited from whatever a pipeline emitted.

    from sirna_ot.labels import LabelConfig, build_strategy

    config = LabelConfig(strategy="seed_enrichment")   # <- the one-line switch
    labels = build_strategy(config).label(dataset)

The module boundary worth knowing about: `records`/`dataset` define what a compound and
a measurement *are* and refuse datasets that cannot support a label; `de` and
`seed_enrichment` compute the quantities; `assemble` turns them into labels;
`sensitivity` reports how far the answer moves when the strategy changes.
"""

from sirna_ot.labels.assemble import (
    STRATEGY_NAMES,
    BinaryStrategy,
    DeCountStrategy,
    LabelConfig,
    LabelSet,
    LabelStrategy,
    SeedEnrichmentStrategy,
    TranscriptLevelStrategy,
    build_strategy,
)
from sirna_ot.labels.dataset import LabelledDataset
from sirna_ot.labels.de import (
    DeThresholds,
    ExpressionFilter,
    ExpressionStrata,
    power_profile,
)
from sirna_ot.labels.records import (
    Chemistry,
    ChemistryConflictError,
    CompoundRecord,
    Condition,
    Dose,
    LabelError,
    Measurement,
    ReplicateConflictError,
    UNRECORDED_CHEMISTRY,
)
from sirna_ot.labels.seed_enrichment import (
    InternalSeedAnnotator,
    SeedAnnotationError,
    SeedAnnotator,
    SeedMatchRAnnotator,
    SuppliedSeedAnnotator,
    enrichment,
)
from sirna_ot.labels.sensitivity import SensitivityReport, run_sensitivity

__all__ = [
    "STRATEGY_NAMES",
    "BinaryStrategy",
    "Chemistry",
    "ChemistryConflictError",
    "CompoundRecord",
    "Condition",
    "DeCountStrategy",
    "DeThresholds",
    "Dose",
    "ExpressionFilter",
    "ExpressionStrata",
    "InternalSeedAnnotator",
    "LabelConfig",
    "LabelError",
    "LabelSet",
    "LabelStrategy",
    "LabelledDataset",
    "Measurement",
    "ReplicateConflictError",
    "SeedAnnotationError",
    "SeedAnnotator",
    "SeedEnrichmentStrategy",
    "SeedMatchRAnnotator",
    "SensitivityReport",
    "SuppliedSeedAnnotator",
    "TranscriptLevelStrategy",
    "UNRECORDED_CHEMISTRY",
    "build_strategy",
    "enrichment",
    "power_profile",
    "run_sensitivity",
]

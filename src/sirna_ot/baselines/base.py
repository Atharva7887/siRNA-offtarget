"""The shared shape every baseline (and later, every model) is held to.

§4's acceptance criterion is that all three baselines "score a held-out set end-to-end
and emit comparable metric objects". Comparable means more than same-dtype: same
instance definition, same split discipline, same metric fields. This module defines
that contract once so the three baselines cannot drift apart.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any, Protocol, runtime_checkable

from sirna_ot.baselines.metrics import DEFAULT_RECALL_TARGETS, MetricResult, evaluate


class BaselineError(ValueError):
    pass


@dataclass(frozen=True)
class Instance:
    """One (compound, transcript) pair -- the Level-2 prediction unit.

    Level 2 asks "which transcripts measurably fall", so the unit is a compound paired
    with a transcript, not a compound alone. Compound-level scorers (the siDirect rule)
    simply return the same value for every transcript of a compound; that is a genuine
    property of the rule and the metrics are built to expose it rather than hide it.
    """

    compound_id: str
    transcript_id: str
    guide: str
    passenger: str | None = None
    #: The programme/campaign a compound belongs to. **Project-disjoint splits are the
    #: headline** (§6.3), because compounds within a programme share target, chemistry
    #: series and often sequence space -- a compound-level split still leaks across them.
    #:
    #: Deliberately not defaulted to `compound_id`: that would silently turn a requested
    #: project split into a compound split and inflate the headline number.
    project_id: str | None = None
    #: Seed-route site counts for THIS transcript, keyed by site class.
    site_counts: Mapping[str, int] = field(default_factory=dict)
    #: Near-match counts for this transcript, keyed by assessed strand.
    near_match_counts: Mapping[str, int] = field(default_factory=dict)
    #: Mismatch positions of the best near-match site on this transcript, in
    #: **guide 5'->3' coordinates** (1-based).
    #:
    #: `None` means *no near-match site was found*; an empty tuple means a site was
    #: found with *zero* mismatches, i.e. perfect complementarity. These are opposite
    #: ends of the risk scale and collapsing them -- the obvious bug, since both are
    #: falsy -- would score the safest transcripts as the most dangerous.
    mismatch_positions: tuple[int, ...] | None = None
    #: Experimental context: experiment, batch, cell system, dose band, timepoint,
    #: platform. Nothing here may describe the compound -- see `batch_only.py`.
    context: Mapping[str, str] = field(default_factory=dict)
    #: Baseline abundance of THIS transcript in the assayed system, in the dataset's own
    #: unit. §6.1's "expression context" family. `None` means not recorded, which is a
    #: different statement from "not expressed" -- a transcript that is absent cannot be
    #: observed to fall, while one whose abundance was never measured might have fallen
    #: unseen. `features/expression.py` keeps the two apart instead of encoding both as 0.
    baseline_expression: float | None = None
    #: Positional chemical modification of the guide and passenger strands, 5'->3'.
    #: `None` means not recorded. Chemistry is a compound identity key, not only a
    #: feature (Egli, Schlegel & Manoharan, RNA 29(4):402-414, 2023) -- see
    #: `labels/records.py`. This field exists so Phase 4 can also *use* it as a feature.
    chemistry: Mapping[str, Any] | None = None

    @property
    def group(self) -> str:
        """The unit a split must respect. Principle 1: rows are not samples."""
        return self.compound_id


@runtime_checkable
class Scorer(Protocol):
    """Anything that turns instances into a risk score.

    Convention: **higher means more likely to be a real off-target.** Rules that are
    naturally phrased the other way round (a low seed Tm means *safer* under siDirect)
    must negate internally, and say so in `describe()`.
    """

    name: str

    def score(self, instances: Sequence[Instance]) -> list[float]: ...

    def describe(self) -> dict[str, Any]:
        """Every parameter that affects the score, for the provenance record."""
        ...


def _require_scores(scorer: Scorer, instances: Sequence[Instance]) -> list[float]:
    scores = scorer.score(instances)
    if len(scores) != len(instances):
        raise BaselineError(
            f"{scorer.name} returned {len(scores)} scores for {len(instances)} instances"
        )
    for index, value in enumerate(scores):
        if value != value or value in (float("inf"), float("-inf")):
            raise BaselineError(
                f"{scorer.name} returned a non-finite score at index {index}: {value!r}"
            )
    return scores


def score_instances(scorer: Scorer, instances: Sequence[Instance]) -> list[float]:
    """Score with length and finiteness enforced.

    A NaN would sort unpredictably and silently corrupt every rank-based metric
    downstream, so it is rejected here rather than discovered in a report.
    """
    if not instances:
        raise BaselineError("no instances to score")
    return _require_scores(scorer, instances)


def evaluate_scorer(
    scorer: Scorer,
    instances: Sequence[Instance],
    labels: Sequence[int],
    *,
    split: str,
    split_unit: str = "compound",
    recall_targets: Sequence[float] = DEFAULT_RECALL_TARGETS,
    notes: Sequence[str] = (),
) -> MetricResult:
    """Run one scorer over a held-out set and emit its metric object."""
    if len(instances) != len(labels):
        raise BaselineError(
            f"{len(instances)} instances but {len(labels)} labels"
        )
    scores = score_instances(scorer, instances)
    return evaluate(
        scores,
        labels,
        scorer=scorer.name,
        split=split,
        split_unit=split_unit,
        groups=[instance.group for instance in instances],
        recall_targets=recall_targets,
        notes=notes,
    )


def evaluate_all(
    scorers: Sequence[Scorer],
    instances: Sequence[Instance],
    labels: Sequence[int],
    *,
    split: str,
    split_unit: str = "compound",
    recall_targets: Sequence[float] = DEFAULT_RECALL_TARGETS,
) -> list[MetricResult]:
    """Evaluate several scorers on one held-out set.

    Enforces the rule that makes the comparison meaningful: **the batch-only control
    must be present.** §1 principle 2 -- it appears in every evaluation, not as an
    occasional sanity check. Without it a reported AUROC has no floor to be read
    against, because experimental structure alone can produce a respectable-looking one.
    """
    names = [scorer.name for scorer in scorers]
    if len(set(names)) != len(names):
        raise BaselineError(f"scorer names must be unique, got {names}")
    if not any(name.startswith("batch_only") for name in names):
        raise BaselineError(
            "every evaluation must include the batch-only negative control "
            f"(principle 2). Got: {names}"
        )
    return [
        evaluate_scorer(
            scorer,
            instances,
            labels,
            split=split,
            split_unit=split_unit,
            recall_targets=recall_targets,
        )
        for scorer in scorers
    ]

"""Differential-expression ingest, and the two corrections §5 makes first-class.

Expression filtering
--------------------
"A transcript not expressed in the assayed cell system *cannot* be observed to fall."
The consequence that is easy to get wrong: such a transcript must leave the
**denominator** as well as the numerator. A DE-count divided by "all annotated
transcripts" is partly a measure of how much of the annotation was irrelevant to the
assay. `ExpressionFilter` therefore returns a filtered set and the sizes on both sides,
and the filter is applied **per condition**, because baseline expression is a property
of the cell system, not of the transcript.

Detection-power correction
--------------------------
The stated premise is that highly expressed transcripts are easier to call as changed,
so a naive count partly measures library depth. That premise is dataset-specific and
worth measuring rather than assuming -- `power_profile()` measures it.

Measured on DeepRNAi (1,844,382 rows), the premise is **largely absent**: the
down-call rate runs 2.19% in the lowest baseline-TPM decile to 2.50% in the highest,
a ratio of 1.1x, and the spread of log2FC is flat (s.d. 0.263 -> 0.258). The reason is
that the depositor had already floor-filtered at 3.3 TPM, removing the low-expression
regime where power actually collapses.

What *is* strongly present in the same data is a confound running the other way: the
share of transcripts carrying a seed match falls from **30.1% in the lowest decile to
15.0% in the highest**, while the seed-vs-no-seed enrichment *rises* with expression
(2.02x -> 3.04x). An unstratified enrichment test therefore mixes a real seed effect
with an expression gradient pointing the opposite way.

So stratification earns its place here, but for the second reason rather than the
first. Both are handled by the same mechanism -- compare like with like inside an
expression stratum -- and `power_profile()` reports which one a given dataset exhibits
instead of asserting either.
"""

from __future__ import annotations

import math
from collections import defaultdict
from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field
from typing import Any

from sirna_ot.labels.records import LabelError, Measurement


@dataclass(frozen=True)
class DeThresholds:
    """What counts as "down". Config, never a constant at a call site."""

    log2fc: float = 0.5
    padj: float = 0.05
    #: Direction. Off-target silencing is a *fall*; an "either" setting exists only so
    #: a report can show the up-regulated count as a sanity check, never as a label.
    direction: str = "down"

    def __post_init__(self) -> None:
        if self.log2fc < 0:
            raise LabelError(
                "log2fc threshold is a magnitude and must be non-negative; the "
                "direction is set by `direction`, not by the sign of the threshold"
            )
        if not 0.0 < self.padj <= 1.0:
            raise LabelError(f"padj threshold must be in (0, 1], got {self.padj}")
        if self.direction not in {"down", "up", "either"}:
            raise LabelError(f"unknown direction {self.direction!r}")

    def calls(self, measurement: Measurement) -> bool:
        if measurement.padj >= self.padj:
            return False
        if self.direction == "down":
            return measurement.log2fc <= -self.log2fc
        if self.direction == "up":
            return measurement.log2fc >= self.log2fc
        return abs(measurement.log2fc) >= self.log2fc

    def describe(self) -> dict[str, Any]:
        return {
            "log2fc": self.log2fc,
            "padj": self.padj,
            "direction": self.direction,
        }


@dataclass(frozen=True)
class ExpressionFilter:
    """Drop transcripts that could not have been observed to fall.

    `min_baseline` is in the dataset's own expression unit (TPM for DeepRNAi). It is
    not defaulted to a "sensible" value: the right floor depends on library depth and
    the DE tool, so a caller must state one, and `0.0` is a legitimate statement that
    no filtering is wanted.
    """

    min_baseline: float = 0.0
    #: Require a transcript to clear the floor in **every** condition it is compared
    #: across, not just its own. Off by default: it changes the measurable set for one
    #: condition based on another, which is only right when conditions are being
    #: compared directly.
    shared_across_conditions: bool = False

    def __post_init__(self) -> None:
        if self.min_baseline < 0:
            raise LabelError("min_baseline must be non-negative")

    def apply(
        self, measurements: Sequence[Measurement]
    ) -> tuple[list[Measurement], dict[str, Any]]:
        """Return the measurable set and a record of what the filter removed."""
        if not measurements:
            return [], {"before": 0, "after": 0, "removed": 0}

        eligible: set[str] | None = None
        if self.shared_across_conditions and self.min_baseline > 0:
            per_condition: dict[tuple[str, ...], set[str]] = defaultdict(set)
            for m in measurements:
                if m.baseline_expression >= self.min_baseline:
                    per_condition[m.condition.key].add(m.transcript_id)
            if per_condition:
                eligible = set.intersection(*per_condition.values())

        kept: list[Measurement] = []
        for m in measurements:
            if m.baseline_expression < self.min_baseline:
                continue
            if eligible is not None and m.transcript_id not in eligible:
                continue
            kept.append(m)

        observed_floor = min(m.baseline_expression for m in measurements)
        record = {
            "min_baseline": self.min_baseline,
            "shared_across_conditions": self.shared_across_conditions,
            "before": len(measurements),
            "after": len(kept),
            "removed": len(measurements) - len(kept),
            "observed_baseline_floor": observed_floor,
            "note": (
                "the measurable off-target set is condition-specific: filtered "
                "transcripts leave the denominator as well as the numerator"
            ),
        }
        if self.min_baseline > 0 and observed_floor >= self.min_baseline:
            record["note_upstream_filter"] = (
                f"this filter removed nothing: the lowest baseline present is "
                f"{observed_floor:.4g}, already at or above the requested floor of "
                f"{self.min_baseline:.4g}. The data was filtered upstream, so our "
                "filter can only tighten, never restore what was dropped."
            )
        return kept, record


@dataclass(frozen=True)
class ExpressionStrata:
    """Bins of baseline expression, used to compare like with like.

    Quantile bins rather than fixed cut-offs: expression distributions differ by orders
    of magnitude between assays, so a fixed TPM boundary means something different in
    each one, while a quantile means the same thing everywhere.
    """

    n_bins: int = 10
    edges: tuple[float, ...] = ()

    def __post_init__(self) -> None:
        if self.n_bins < 1:
            raise LabelError("n_bins must be at least 1")

    @classmethod
    def fit(cls, measurements: Sequence[Measurement], n_bins: int = 10) -> "ExpressionStrata":
        values = sorted(m.baseline_expression for m in measurements)
        if not values:
            raise LabelError("cannot fit expression strata on an empty set")
        n_bins = max(1, min(n_bins, len(set(values))))
        edges: list[float] = []
        for i in range(1, n_bins):
            idx = int(round(i * len(values) / n_bins))
            idx = min(max(idx, 0), len(values) - 1)
            edges.append(values[idx])
        # Collapse duplicate edges: a heavily tied distribution yields fewer real bins,
        # and silently keeping empty ones would make the stratified test look finer
        # grained than the data supports.
        deduped = tuple(sorted(set(edges)))
        return cls(n_bins=len(deduped) + 1, edges=deduped)

    def bin_of(self, value: float) -> int:
        lo, hi = 0, len(self.edges)
        while lo < hi:
            mid = (lo + hi) // 2
            if value < self.edges[mid]:
                hi = mid
            else:
                lo = mid + 1
        return lo

    def describe(self) -> dict[str, Any]:
        return {"n_bins": self.n_bins, "edges": list(self.edges)}


def power_profile(
    measurements: Sequence[Measurement],
    thresholds: DeThresholds,
    strata: ExpressionStrata | None = None,
) -> dict[str, Any]:
    """Measure whether detection power actually varies with expression, here.

    Returns the per-stratum call rate and the top/bottom ratio. A ratio near 1 says the
    naive count is *not* materially measuring library depth in this dataset, which is
    worth stating in a report rather than applying a correction that does nothing and
    implying it mattered.
    """
    if not measurements:
        raise LabelError("cannot profile detection power on an empty set")
    strata = strata or ExpressionStrata.fit(measurements)

    counts: dict[int, int] = defaultdict(int)
    calls: dict[int, int] = defaultdict(int)
    lo: dict[int, float] = {}
    hi: dict[int, float] = {}
    for m in measurements:
        b = strata.bin_of(m.baseline_expression)
        counts[b] += 1
        calls[b] += int(thresholds.calls(m))
        lo[b] = min(lo.get(b, m.baseline_expression), m.baseline_expression)
        hi[b] = max(hi.get(b, m.baseline_expression), m.baseline_expression)

    rows = []
    for b in sorted(counts):
        rows.append(
            {
                "bin": b,
                "n": counts[b],
                "baseline_low": lo[b],
                "baseline_high": hi[b],
                "call_rate": calls[b] / counts[b] if counts[b] else None,
            }
        )
    rates = [r["call_rate"] for r in rows if r["call_rate"] is not None]
    ratio = None
    if len(rates) >= 2 and rates[0] > 0:
        ratio = rates[-1] / rates[0]

    verdict = "undetermined"
    if ratio is not None:
        if ratio >= 1.5 or ratio <= 1 / 1.5:
            verdict = "expression-dependent"
        else:
            verdict = "approximately flat"
    return {
        "strata": strata.describe(),
        "bins": rows,
        "top_over_bottom_call_rate": ratio,
        "verdict": verdict,
        "interpretation": (
            "A ratio far from 1 means a naive DE count partly measures detection power "
            "and the stratified statistic should be preferred. A ratio near 1 means the "
            "correction is available but is not doing work on this dataset -- which is "
            "itself worth reporting, rather than applying it silently."
        ),
    }


@dataclass(frozen=True)
class StratifiedCount:
    """A DE count and its expression-matched expectation.

    `excess` is the count above what the dataset's own background rate predicts for the
    same mix of expression strata. It is the detection-power-corrected quantity: a
    compound whose downregulated transcripts sit exactly where the background sits
    scores ~0 however many of them there are.
    """

    observed: int
    expected: float
    measurable: int
    per_bin: tuple[dict[str, Any], ...] = field(default_factory=tuple)

    @property
    def excess(self) -> float:
        return self.observed - self.expected

    @property
    def ratio(self) -> float | None:
        return self.observed / self.expected if self.expected > 0 else None

    def describe(self) -> dict[str, Any]:
        return {
            "observed": self.observed,
            "expected": self.expected,
            "excess": self.excess,
            "ratio": self.ratio,
            "measurable": self.measurable,
        }


def background_rates(
    measurements: Sequence[Measurement],
    thresholds: DeThresholds,
    strata: ExpressionStrata,
) -> dict[int, float]:
    """Per-stratum call rate over the whole dataset -- the null a compound is judged against.

    Computed across all compounds on purpose: the background is "how often a transcript
    at this expression level gets called down by *anything* here", which captures assay
    and pipeline behaviour that no single compound can reveal.
    """
    counts: dict[int, int] = defaultdict(int)
    calls: dict[int, int] = defaultdict(int)
    for m in measurements:
        b = strata.bin_of(m.baseline_expression)
        counts[b] += 1
        calls[b] += int(thresholds.calls(m))
    return {b: calls[b] / counts[b] for b in counts if counts[b]}


def stratified_count(
    measurements: Sequence[Measurement],
    thresholds: DeThresholds,
    strata: ExpressionStrata,
    rates: dict[int, float],
) -> StratifiedCount:
    """Count the down-calls for one unit, with its expression-matched expectation."""
    observed = 0
    expected = 0.0
    per_bin: dict[int, dict[str, Any]] = {}
    for m in measurements:
        b = strata.bin_of(m.baseline_expression)
        entry = per_bin.setdefault(
            b, {"bin": b, "measurable": 0, "observed": 0, "expected": 0.0}
        )
        entry["measurable"] += 1
        hit = int(thresholds.calls(m))
        entry["observed"] += hit
        entry["expected"] += rates.get(b, 0.0)
        observed += hit
        expected += rates.get(b, 0.0)
    return StratifiedCount(
        observed=observed,
        expected=expected,
        measurable=len(measurements),
        per_bin=tuple(per_bin[b] for b in sorted(per_bin)),
    )

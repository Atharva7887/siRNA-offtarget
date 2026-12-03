"""How much of the measured knockdown could a hybridisation model *ever* explain?

Phase 3.5 scored the seed route against a transcript-level DE label and found candidate
reduction at 90% recall to be exactly 1.000 — none. The cause is not the scorer: 49.2%
of downregulated transcripts carry no canonical seed site, so no seed-only score can
reach 90% recall while discarding anything. Chasing that target is chasing transcripts
that did not fall by hybridisation.

This module puts a number on the ceiling, so a recall target can be set against what is
achievable rather than against 1.0.

The quantity, and why it is not circular
----------------------------------------
It is tempting to "fix" the label by declaring a transcript a true off-target only if it
is both downregulated *and* carries a seed site. That is circular — the label would be
defined by the feature being scored, and the resulting metric would measure nothing.

Instead this is the standard epidemiological decomposition, which uses only the
*rates*, never a per-transcript assignment:

    RR  = P(down | hybridisation evidence) / P(down | none)
    AF  = (RR - 1) / RR                     attributable fraction among the exposed
    PAF = AF * positives_exposed / positives_total

`AF` is the share of down-calls *among evidence-bearing transcripts* that would not have
happened without the evidence. `PAF` scales that to all positives. **PAF is an upper
bound on the recall any predictor built on that evidence can meaningfully achieve**,
because the remaining positives fell for reasons the evidence does not describe.

What it cannot do is say *which* transcripts those are. The fraction is a population
quantity; per-transcript attribution is not identified by this data and is not attempted.

Stratification
--------------
Rates are combined across baseline-expression strata (Mantel-Haenszel), for the reason
`de.py` records: in DeepRNAi the share of transcripts carrying a seed match falls from
30.1% in the lowest expression decile to 15.0% in the highest, so an unstratified rate
ratio mixes the seed effect with an expression gradient running the other way.
"""

from __future__ import annotations

import math
import random
from collections import defaultdict
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any

from sirna_ot.labels.de import DeThresholds, ExpressionStrata
from sirna_ot.labels.records import LabelError, Measurement


@dataclass(frozen=True)
class AttributableFraction:
    """The ceiling, with the counts it was derived from."""

    #: Name of the evidence tested, e.g. "canonical seed site" or "seed or near-match".
    evidence: str
    n_rows: int
    n_positive: int
    n_exposed: int
    n_positive_exposed: int
    rate_exposed: float
    rate_unexposed: float
    risk_ratio: float | None
    attributable_fraction_exposed: float | None
    population_attributable_fraction: float | None
    paf_interval: tuple[float, float] | None = None
    n_strata: int = 0
    notes: tuple[str, ...] = field(default_factory=tuple)

    @property
    def recall_ceiling(self) -> float | None:
        """Upper bound on meaningful recall for any predictor using this evidence."""
        return self.population_attributable_fraction

    def describe(self) -> dict[str, Any]:
        return {
            "evidence": self.evidence,
            "n_rows": self.n_rows,
            "n_positive": self.n_positive,
            "n_exposed": self.n_exposed,
            "n_positive_exposed": self.n_positive_exposed,
            "rate_exposed": self.rate_exposed,
            "rate_unexposed": self.rate_unexposed,
            "risk_ratio": self.risk_ratio,
            "attributable_fraction_exposed": self.attributable_fraction_exposed,
            "population_attributable_fraction": self.population_attributable_fraction,
            "paf_95ci": list(self.paf_interval) if self.paf_interval else None,
            "recall_ceiling": self.recall_ceiling,
            "n_strata": self.n_strata,
            "notes": list(self.notes),
        }

    def render(self) -> str:
        if self.population_attributable_fraction is None:
            return (
                f"{self.evidence}: attributable fraction undefined "
                f"({self.n_positive} positive(s), {self.n_exposed} exposed)"
            )
        ci = (
            f" [{self.paf_interval[0]:.1%}, {self.paf_interval[1]:.1%}]"
            if self.paf_interval
            else ""
        )
        return (
            f"{self.evidence:<28} RR "
            f"{'inf' if self.risk_ratio == float('inf') else format(self.risk_ratio, '.2f'):>6}  "
            f"AF(exposed) {self.attributable_fraction_exposed:.1%}  "
            f"recall ceiling {self.population_attributable_fraction:.1%}{ci}"
        )


def _mantel_haenszel_rr(
    strata: Mapping[int, tuple[int, int, int, int]]
) -> float | None:
    """MH combined risk ratio from per-stratum (pos_exposed, n_exposed, pos_un, n_un)."""
    numerator = denominator = 0.0
    for pos_e, n_e, pos_u, n_u in strata.values():
        n = n_e + n_u
        if n == 0 or n_e == 0 or n_u == 0:
            continue  # a stratum with one arm empty compares nothing
        numerator += pos_e * n_u / n
        denominator += pos_u * n_e / n
    if denominator <= 0:
        # No down-calls at all among the unexposed. The risk ratio is then genuinely
        # unbounded rather than unknown -- every positive sits on the exposed side --
        # so it is reported as infinite and the attributable fraction resolves to 1.
        # Returning None here instead would discard the strongest possible evidence,
        # the same way an undefined odds ratio scored 0 in `seed_enrichment` before it
        # was corrected.
        return math.inf if numerator > 0 else None
    return numerator / denominator


def attributable_fraction(
    measurements: Sequence[Measurement],
    evidence: Mapping[tuple[str, str], bool],
    thresholds: DeThresholds,
    *,
    evidence_name: str = "hybridisation evidence",
    strata: ExpressionStrata | None = None,
    n_bootstrap: int = 200,
    seed: int = 1734,
) -> AttributableFraction:
    """Estimate the recall ceiling for a predictor built on `evidence`.

    `evidence` is keyed by (compound_id, transcript_id) and says whether that pair
    carries the hybridisation evidence in question. A pair absent from the mapping is
    treated as **not exposed**, which is correct when every pair was assessed; callers
    that assessed only a subset must pass the full mapping, because an unassessed pair
    silently counted as unexposed inflates the apparent risk ratio.
    """
    if not measurements:
        raise LabelError("cannot compute an attributable fraction on no measurements")
    usable = [m for m in measurements if not m.is_on_target]
    if not usable:
        raise LabelError("every measurement is on-target; nothing to attribute")
    strata = strata or ExpressionStrata.fit(usable)

    per_stratum: dict[int, list[int]] = defaultdict(lambda: [0, 0, 0, 0])
    # Cluster the bootstrap on the compound: transcripts within a compound share a
    # guide and are not independent (principle 1).
    by_compound: dict[str, list[tuple[int, bool, bool]]] = defaultdict(list)

    n_positive = n_exposed = n_positive_exposed = 0
    for m in usable:
        exposed = bool(evidence.get((m.compound_id, m.transcript_id), False))
        down = thresholds.calls(m)
        bin_index = strata.bin_of(m.baseline_expression)
        cell = per_stratum[bin_index]
        if exposed:
            cell[1] += 1
            cell[0] += int(down)
            n_exposed += 1
            n_positive_exposed += int(down)
        else:
            cell[3] += 1
            cell[2] += int(down)
        n_positive += int(down)
        by_compound[m.compound_id].append((bin_index, exposed, down))

    def _estimate(
        buckets: Mapping[int, Sequence[int]], positives: int, positives_exposed: int
    ) -> tuple[float | None, float | None, float | None]:
        rr = _mantel_haenszel_rr(
            {k: (v[0], v[1], v[2], v[3]) for k, v in buckets.items()}
        )
        if rr is None or rr <= 0 or positives == 0:
            return rr, None, None
        # An infinite risk ratio means nothing fell without the evidence, so every
        # exposed positive is attributable to it.
        af = 1.0 if math.isinf(rr) else (rr - 1.0) / rr
        paf = af * positives_exposed / positives
        return rr, af, max(0.0, min(1.0, paf))

    risk_ratio, af_exposed, paf = _estimate(
        {k: tuple(v) for k, v in per_stratum.items()}, n_positive, n_positive_exposed
    )

    # Cluster bootstrap over compounds for the PAF interval.
    interval: tuple[float, float] | None = None
    if paf is not None and n_bootstrap > 0 and len(by_compound) >= 3:
        rng = random.Random(seed)
        compounds = sorted(by_compound)
        samples: list[float] = []
        for _ in range(n_bootstrap):
            drawn = [rng.choice(compounds) for _ in compounds]
            buckets: dict[int, list[int]] = defaultdict(lambda: [0, 0, 0, 0])
            positives = positives_exposed = 0
            for compound in drawn:
                for bin_index, exposed, down in by_compound[compound]:
                    cell = buckets[bin_index]
                    if exposed:
                        cell[1] += 1
                        cell[0] += int(down)
                        positives_exposed += int(down)
                    else:
                        cell[3] += 1
                        cell[2] += int(down)
                    positives += int(down)
            _, _, resampled = _estimate(
                {k: tuple(v) for k, v in buckets.items()}, positives, positives_exposed
            )
            if resampled is not None:
                samples.append(resampled)
        if len(samples) >= 20:
            samples.sort()
            low = samples[int(0.025 * (len(samples) - 1))]
            high = samples[int(0.975 * (len(samples) - 1))]
            interval = (low, high)

    notes: list[str] = [
        "PAF is an upper bound on meaningful recall for a predictor using this "
        "evidence; the remaining positives fell for reasons the evidence does not "
        "describe.",
        "This is a population quantity. It does not say which transcripts are "
        "attributable, and per-transcript attribution is not identified by this data.",
    ]
    if risk_ratio is not None and risk_ratio <= 1.0:
        notes.append(
            f"risk ratio is {risk_ratio:.2f}, at or below 1: this evidence carries no "
            "detectable excess risk here, so no recall is attributable to it."
        )

    return AttributableFraction(
        evidence=evidence_name,
        n_rows=len(usable),
        n_positive=n_positive,
        n_exposed=n_exposed,
        n_positive_exposed=n_positive_exposed,
        rate_exposed=(n_positive_exposed / n_exposed) if n_exposed else 0.0,
        rate_unexposed=(
            (n_positive - n_positive_exposed) / (len(usable) - n_exposed)
            if len(usable) > n_exposed
            else 0.0
        ),
        risk_ratio=risk_ratio,
        attributable_fraction_exposed=af_exposed,
        population_attributable_fraction=paf,
        paf_interval=interval,
        n_strata=len(per_stratum),
        notes=tuple(notes),
    )


def reduction_curve(
    scores: Sequence[float], labels: Sequence[int], targets: Sequence[float]
) -> list[dict[str, Any]]:
    """Candidate retention at each recall target -- §10's commercial number.

    Reported against **achievable** recall targets rather than a fixed 0.90: once the
    ceiling is known, asking for recall above it guarantees retention 1.0 and tells a
    reader nothing about the scorer.
    """
    if len(scores) != len(labels):
        raise LabelError(f"{len(scores)} scores but {len(labels)} labels")
    total_positive = sum(1 for value in labels if value)
    if total_positive == 0:
        raise LabelError("no positives; a recall target is undefined")

    order = sorted(range(len(scores)), key=lambda i: (-scores[i], i))
    rows: list[dict[str, Any]] = []
    for target in targets:
        needed = math.ceil(target * total_positive)
        found = 0
        kept = 0
        for rank, index in enumerate(order, start=1):
            if labels[index]:
                found += 1
            if found >= needed:
                kept = rank
                break
        else:
            kept = len(order)
        rows.append(
            {
                "recall_target": target,
                "candidates_kept": kept,
                "retention": kept / len(order),
                "reduction_fold": (len(order) / kept) if kept else None,
            }
        )
    return rows

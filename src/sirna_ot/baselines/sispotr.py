"""siSPOTR POTS baseline (§4.2) -- Potential Off-Target Score.

A weighted sum of canonical seed-complement site counts in 3' UTRs:

    POTS = sum over site classes of  weight[class] * count[class]

Weights are the published mean repression magnitudes per site class, from the
miRNA-repression literature siSPOTR draws on -- the fraction of transcripts bearing
that site class that are measurably repressed:

    8mer      14.6%
    7mer-m8    7.7%
    7mer-A1    6.6%
    6mer       3.6%

**These are the reference weights, not laws.** §4.2 requires them to be refittable, so
they live in `PotsWeights` and can be replaced wholesale by a fit on client data. The
published values are the starting point and the fallback, nothing more.

Two scopes, one formula
-----------------------
The same weighted sum serves both:

* **Transcript-level** -- counts for one transcript give that transcript's predicted
  seed-driven repression. This is the Level-2 prediction unit.
* **Compound-level** -- counts summed over the whole 3' UTR-ome give the classic POTS,
  a single promiscuity number per siRNA. This is what siSPOTR publishes.

`pots_score` does not care which it is given, which is the point: the compound-level
number is just the transcript-level one aggregated, and keeping one implementation
means they cannot disagree.

Orientation
-----------
Site counts come from `enumerate/seed.py`, which types sites in the TARGET sense. The
published POTS lookup table is keyed by the target-sense 7-mer too, so a guide's key is
`reverse_complement(guide[1:8])`. Getting this backwards is silent -- the reverse
complement of a 7-mer is still a valid 7-mer with a plausible-looking score. See
docs/pots_validation_spec.md.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any

from sirna_ot.baselines.base import Instance
from sirna_ot.enumerate.seed import SEED_SITE_CLASSES

#: Published per-site-class repression magnitudes. Refittable -- see module docstring.
PUBLISHED_POTS_WEIGHTS: dict[str, float] = {
    "8mer": 14.6,
    "7mer-m8": 7.7,
    "7mer-A1": 6.6,
    "6mer": 3.6,
}


class PotsError(ValueError):
    pass


@dataclass(frozen=True)
class PotsWeights:
    """Per-site-class weights, with their provenance attached.

    `provenance` is not bookkeeping: a POTS computed with refitted weights is a
    different quantity from the published one and must never be reported as though it
    were siSPOTR's number.
    """

    weights: Mapping[str, float] = field(
        default_factory=lambda: dict(PUBLISHED_POTS_WEIGHTS)
    )
    provenance: str = "published siSPOTR weights"

    def __post_init__(self) -> None:
        missing = set(SEED_SITE_CLASSES) - set(self.weights)
        if missing:
            raise PotsError(f"no weight for site class(es): {sorted(missing)}")
        unknown = set(self.weights) - set(SEED_SITE_CLASSES)
        if unknown:
            raise PotsError(f"weights for unknown site class(es): {sorted(unknown)}")
        negative = {k: v for k, v in self.weights.items() if v < 0}
        if negative:
            raise PotsError(f"weights must be non-negative, got {negative}")

    def refit(self, weights: Mapping[str, float], provenance: str) -> "PotsWeights":
        """Return a new weight set. Provenance is mandatory, not optional."""
        if not provenance.strip():
            raise PotsError("refitted weights must carry a provenance string")
        return PotsWeights(weights=dict(weights), provenance=provenance)


def pots_score(
    site_counts: Mapping[str, int], weights: PotsWeights | None = None
) -> float:
    """Weighted sum of seed-site counts.

    Missing classes count as zero -- `classify_seed_sites` always emits explicit zeros,
    so a missing key here means the caller built the mapping some other way, and
    treating absence as zero is the only coherent reading.
    """
    active = weights or PotsWeights()
    unknown = set(site_counts) - set(SEED_SITE_CLASSES)
    if unknown:
        raise PotsError(f"unknown site class(es) in counts: {sorted(unknown)}")
    return sum(
        active.weights[site_class] * site_counts.get(site_class, 0)
        for site_class in SEED_SITE_CLASSES
    )


@dataclass(frozen=True)
class PotsRule:
    """Rank transcripts by predicted seed-driven repression.

    Higher score = higher predicted off-target risk, matching the repo convention
    without negation: more sites, weighted by how strongly each class represses, means
    more predicted silencing.

    Unlike the siDirect seed-Tm rule, this **does** vary by transcript, because the site
    counts do. That makes it the only one of the three Phase-2 baselines that can rank
    within a compound.
    """

    weights: PotsWeights = PotsWeights()
    name: str = "sispotr_pots"

    def score(self, instances: Sequence[Instance]) -> list[float]:
        return [pots_score(instance.site_counts, self.weights) for instance in instances]

    def describe(self) -> dict[str, Any]:
        return {
            "rule": "siSPOTR POTS (weighted seed-site count)",
            "weights": dict(sorted(self.weights.weights.items())),
            "weights_provenance": self.weights.provenance,
            "site_classes": list(SEED_SITE_CLASSES),
            "scope": "transcript-level",
            "direction": "more weighted sites = higher predicted off-target risk",
        }


def compound_pots(
    per_transcript_counts: Sequence[Mapping[str, int]],
    weights: PotsWeights | None = None,
) -> float:
    """The classic compound-level POTS: the transcript-level score, aggregated.

    Equivalent to summing counts first and scoring once; computed this way so that the
    identity is obvious and testable rather than assumed.
    """
    return sum(pots_score(counts, weights) for counts in per_transcript_counts)


def pots_percentile(score: float, distribution: Sequence[float]) -> float:
    """Where `score` sits in a reference distribution, as a percentile (0-100).

    siSPOTR reports POTS as a percentile across all 16,384 seeds, not as a raw sum.
    Building that distribution for our own reference needs the seed route run for every
    7-mer -- roughly 9 s each, so ~41 CPU-hours. Worth doing once and caching, but it is
    Phase-3 work, not a Phase-2 blocker. Until then the raw score ranks perfectly well;
    only the human-readable percentile is missing.
    """
    if not distribution:
        raise PotsError("cannot take a percentile of an empty distribution")
    at_or_below = sum(1 for value in distribution if value <= score)
    return 100.0 * at_or_below / len(distribution)

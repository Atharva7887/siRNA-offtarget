"""siDirect 2.0 baseline (§4.1) -- clean-room reimplementation from the paper.

Two criteria, from Ui-Tei et al. (2008) / Naito et al. (2009):

1. **Seed-duplex melting temperature.** The seed (guide positions 2-8) paired with its
   perfect complement. A *low* Tm predicts *fewer* seed-dependent off-target effects.
2. **At least two mismatches** to any unintended transcript across positions 2-20, on
   both strands.

No siDirect source is distributed and no licence is stated; third_party/LICENCES.md
records this as REIMPLEMENT ONLY. Algorithms and thresholds are not copyrightable, and
the paper is CC BY 2.0, so reimplementing from the published description is the route
taken here. Nothing was copied.

The threshold problem, stated plainly
-------------------------------------
The published cutoff is **21.5 degC**, derived with **Freier et al. 1986** parameters.
`thermo.py` uses **Xia et al. 1998**, which is the better modern parameter set but puts
Tm on a *different scale*. Tm also moves with strand concentration, which the paper does
not pin down. So 21.5 is **not** transferable, and §4.1 requires re-deriving it on
current data with stated uncertainty.

Rather than silently inherit a number that no longer means what it says, the threshold
is a config value with explicit provenance. Ranking (`score`) needs no threshold and is
unaffected. The binary verdict (`classify`) still works -- the acceptance criterion
requires end-to-end scoring -- but every result it produces carries the caveat into the
metric object's `notes`, so it reaches the artefact rather than dying in a docstring.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any, Literal

from sirna_ot.baselines.base import Instance
from sirna_ot.nucleic import normalise
from sirna_ot.thermo import duplex_thermo

#: The published value. Kept named, not inlined, so its provenance travels with it.
PUBLISHED_TM_THRESHOLD_C = 21.5
PUBLISHED_TM_PARAMETER_SET = "Freier 1986"

_CAVEAT = (
    f"seed-Tm threshold is the published {PUBLISHED_TM_THRESHOLD_C} degC, derived with "
    f"{PUBLISHED_TM_PARAMETER_SET} parameters; this implementation uses Xia 1998, which "
    "is a different Tm scale. Threshold must be re-derived before the verdict is relied on."
)


def seed_melting_temperature(
    guide: str,
    *,
    seed_start: int = 2,
    seed_end: int = 8,
    strand_concentration: float = 1e-6,
) -> float:
    """Tm (degC) of the seed duplex, i.e. guide[seed_start..seed_end] fully paired.

    Positions are 1-based guide coordinates, inclusive, per the TargetScan convention
    used throughout this repo.
    """
    seq = normalise(guide, name="guide", allow_n=False)
    if len(seq) < seed_end:
        raise ValueError(
            f"guide of length {len(seq)} is too short for seed positions "
            f"{seed_start}-{seed_end}"
        )
    seed = seq[seed_start - 1 : seed_end]
    return duplex_thermo(seed).melting_temperature(strand_concentration)


def mismatches_in_window(
    mismatch_positions: Sequence[int] | None, *, start: int = 2, end: int = 20
) -> int | None:
    """How many mismatches fall in guide positions [start, end], 1-based inclusive.

    Returns `None` when `mismatch_positions` is None, meaning no near-match site exists
    on this transcript at all. That is emphatically **not** zero mismatches: zero means
    perfect complementarity, the single riskiest case. Both are falsy in Python, which
    is exactly why this returns None rather than 0 and callers must branch on it.

    Positions must already be in **guide 5'->3' coordinates**. bowtie2 reports
    reverse-strand hits in alignment space, which runs the other way; `align.py`
    re-maps them. Feeding raw alignment positions here would mirror the window and
    count 3'-end mismatches as seed-region ones.
    """
    if mismatch_positions is None:
        return None
    return sum(1 for position in mismatch_positions if start <= position <= end)


@dataclass(frozen=True)
class SiDirectConfig:
    seed_start: int = 2
    seed_end: int = 8
    strand_concentration: float = 1e-6
    tm_threshold_c: float = PUBLISHED_TM_THRESHOLD_C
    tm_threshold_provenance: Literal["published_freier_1986", "rederived"] = (
        "published_freier_1986"
    )
    specificity_window: tuple[int, int] = (2, 20)
    min_mismatches: int = 2


@dataclass(frozen=True)
class SeedTmRule:
    """Criterion 1 alone: rank by seed-duplex Tm.

    Higher score = higher predicted off-target risk, per the repo-wide convention. Tm
    already points that way (a *high* seed Tm predicts *more* seed-dependent silencing),
    so no negation is needed here.

    This score is **constant within a compound** -- the seed does not vary by
    transcript. That is a real property of the rule, not a defect, and it means this
    baseline can only separate compounds, never rank transcripts within one. The metric
    object says so via its tie handling and `distinct_scores`.
    """

    config: SiDirectConfig = SiDirectConfig()
    name: str = "sidirect_seed_tm"

    def score(self, instances: Sequence[Instance]) -> list[float]:
        cache: dict[str, float] = {}
        scores = []
        for instance in instances:
            if instance.guide not in cache:
                cache[instance.guide] = seed_melting_temperature(
                    instance.guide,
                    seed_start=self.config.seed_start,
                    seed_end=self.config.seed_end,
                    strand_concentration=self.config.strand_concentration,
                )
            scores.append(cache[instance.guide])
        return scores

    def classify(self, instances: Sequence[Instance]) -> list[bool]:
        """True = flagged as off-target-prone (seed Tm at or above threshold)."""
        threshold = self.config.tm_threshold_c
        return [score >= threshold for score in self.score(instances)]

    @property
    def caveats(self) -> tuple[str, ...]:
        if self.config.tm_threshold_provenance == "published_freier_1986":
            return (_CAVEAT,)
        return ()

    def describe(self) -> dict[str, Any]:
        return {
            "rule": "siDirect 2.0 criterion 1 (seed duplex Tm)",
            "parameter_set": "Xia 1998 / Turner 2004",
            "seed_positions": [self.config.seed_start, self.config.seed_end],
            "strand_concentration_m": self.config.strand_concentration,
            "tm_threshold_c": self.config.tm_threshold_c,
            "tm_threshold_provenance": self.config.tm_threshold_provenance,
            "direction": "higher Tm = higher predicted off-target risk",
            "caveats": list(self.caveats),
        }


@dataclass(frozen=True)
class SiDirectRule:
    """Both criteria combined -- the published rule as an off-target risk score.

    An instance is risky when the seed Tm is high **and** the guide pairs the transcript
    too well (fewer than `min_mismatches` mismatches across the specificity window).

    Combining them as a sum of two standardised-in-spirit terms would invent a weighting
    the paper never specified. Instead the score is lexicographic in effect: the
    specificity term dominates, with Tm breaking ties within it. That keeps the rule's
    own structure -- siDirect treats <2 mismatches as disqualifying, not as a soft
    penalty -- and avoids fabricating a trade-off.
    """

    config: SiDirectConfig = SiDirectConfig()
    name: str = "sidirect_full"
    #: Weight on the specificity term. Large enough to dominate any realistic Tm.
    specificity_weight: float = 1000.0

    def _tm(self, instances: Sequence[Instance]) -> list[float]:
        return SeedTmRule(config=self.config).score(instances)

    def score(self, instances: Sequence[Instance]) -> list[float]:
        start, end = self.config.specificity_window
        tms = self._tm(instances)
        scores = []
        for instance, tm in zip(instances, tms):
            observed = mismatches_in_window(
                instance.mismatch_positions, start=start, end=end
            )
            # No near-match site at all: the specificity criterion is satisfied as
            # comfortably as it can be, so no penalty. Scoring this as 0 mismatches
            # would rank the safest transcripts as the most dangerous.
            if observed is None:
                deficit = 0
            else:
                # How far short of the required mismatch count this site falls. 0 when
                # adequately mismatched, growing as pairing tightens.
                deficit = max(0, self.config.min_mismatches - observed)
            scores.append(self.specificity_weight * deficit + tm)
        return scores

    def classify(self, instances: Sequence[Instance]) -> list[bool]:
        """True = flagged. Published rule: fails *either* criterion."""
        start, end = self.config.specificity_window
        tms = self._tm(instances)
        flags = []
        for instance, tm in zip(instances, tms):
            observed = mismatches_in_window(
                instance.mismatch_positions, start=start, end=end
            )
            under_specified = (
                observed is not None and observed < self.config.min_mismatches
            )
            flags.append(tm >= self.config.tm_threshold_c or under_specified)
        return flags

    @property
    def caveats(self) -> tuple[str, ...]:
        return SeedTmRule(config=self.config).caveats

    def describe(self) -> dict[str, Any]:
        described = SeedTmRule(config=self.config).describe()
        described.update(
            {
                "rule": "siDirect 2.0, both criteria",
                "specificity_window": list(self.config.specificity_window),
                "min_mismatches": self.config.min_mismatches,
                "specificity_weight": self.specificity_weight,
                "combination": (
                    "specificity deficit dominates; seed Tm breaks ties within it. "
                    "The paper specifies no trade-off between the two criteria, so none "
                    "is invented."
                ),
            }
        )
        return described

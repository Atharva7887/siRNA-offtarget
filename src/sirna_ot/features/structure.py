"""Structure family (§6.1): is the seed site actually reachable?

The hypothesis: a canonical seed site sitting in a structurally occluded stretch of 3'
UTR should not repress. If true, accessibility separates the ~27% of pairs that carry a
site into those that can act and those that cannot — which is the one place
`docs/recall_ceiling.md` leaves open to a feature, since it cannot raise the 34% ceiling
but it can sharpen precision underneath it.

Honest about absence
--------------------
Three different situations must not collapse into one number:

| situation | `*_present` | value columns |
|---|---|---|
| transcript folded, sites found | 1.0 | measured |
| transcript folded, **no seed site** | 0.0 | `ABSENT_FILL` |
| transcript **never folded** | 0.0 | `ABSENT_FILL`, and `struct_unfolded` = 1.0 |

The second and third are opposites in meaning — "there is nothing to be accessible" vs
"we did not look" — so they get separate indicator columns. Encoding either as a plain
0.0 accessibility would tell a model that an unexamined transcript is a tightly folded
one.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping
from dataclasses import dataclass
from typing import Any

from sirna_ot.baselines.base import Instance
from sirna_ot.enumerate.seed import classify_seed_sites
from sirna_ot.features.accessibility import AccessibilityLookup
from sirna_ot.features.base import ABSENT_FILL

#: Context lengths scored at each site, as §6.1's "several window sizes".
#: 1 = the single 3'-most base; 8 = roughly a seed site; 15 = site plus flank.
DEFAULT_CONTEXT_LENGTHS: tuple[int, ...] = (1, 8, 15)


class StructureError(ValueError):
    pass


def site_requests(
    guide: str,
    region: str,
    *,
    seed_start: int = 2,
    seed_end: int = 8,
    context_lengths: tuple[int, ...] = DEFAULT_CONTEXT_LENGTHS,
) -> list[tuple[int, int]]:
    """`(end_1based, length)` pairs needed to score every seed site in `region`.

    Used both by the precompute pass (to know what to extract from a fold) and by the
    family (to look it up), so the two cannot drift apart.
    """
    requests: list[tuple[int, int]] = []
    for site in classify_seed_sites(
        guide, region, seed_start=seed_start, seed_end=seed_end
    ):
        # SeedSite coordinates are **1-based inclusive** (see its docstring), and
        # RNAplfold's _lunp rows are 1-based positions, so `site.end` is already the
        # row we want. Adding 1 here reads the window one base 3' of the real site --
        # at l=1 that is a different nucleotide entirely, and a site ending at the
        # last base of the UTR falls off the end and is silently dropped.
        requests.append((site.end, site.length))
        for length in context_lengths:
            requests.append((site.end, length))
    return requests


#: Columns that describe **whether there is a site at all**, not how open it is.
#: These carry the seed signal, which is already measured by POTS and by the
#: recall-ceiling work (RR 2.85). Keeping them in a family labelled "structure" makes
#: an ablation report seed presence as though it were accessibility -- the first run of
#: this ablation did exactly that, with `struct_present` the largest weight by far.
PRESENCE_COLUMNS: tuple[str, ...] = (
    "struct_n_sites_scored",
    "struct_present",
    "struct_unfolded",
)


@dataclass(frozen=True)
class StructureFamily:
    """Accessibility of a guide's seed sites in a transcript's 3' UTR.

    `group` splits the columns into two ablatable families:

    * ``"presence"`` -- is there a site, how many, was the transcript folded.
    * ``"accessibility"`` -- how open those sites are. **The actual hypothesis.**

    Run as two families, `without_accessibility` vs `all` answers the question that
    matters: does openness add anything *conditional on a site being there*? Run as one
    family (``"all"``), it cannot, because presence dominates.
    """

    lookup: AccessibilityLookup
    #: transcript_id -> 3' UTR sequence.
    utrs: Mapping[str, str]
    seed_start: int = 2
    seed_end: int = 8
    context_lengths: tuple[int, ...] = DEFAULT_CONTEXT_LENGTHS
    group: str = "all"
    name: str = "structure"

    def __post_init__(self) -> None:
        if self.group not in ("all", "presence", "accessibility"):
            raise StructureError(
                f"unknown group {self.group!r}; expected all|presence|accessibility"
            )

    @property
    def _all_columns(self) -> tuple[str, ...]:
        cols = ["struct_site_acc_max", "struct_site_acc_mean"]
        for length in self.context_lengths:
            cols.append(f"struct_u{length}_max")
        cols.extend(PRESENCE_COLUMNS)
        return tuple(cols)

    @property
    def columns(self) -> tuple[str, ...]:
        if self.group == "presence":
            return tuple(c for c in self._all_columns if c in PRESENCE_COLUMNS)
        if self.group == "accessibility":
            return tuple(c for c in self._all_columns if c not in PRESENCE_COLUMNS)
        return self._all_columns

    def _select(self, values: dict[str, float]) -> dict[str, float]:
        return {column: values[column] for column in self.columns}

    def _absent(self, *, unfolded: bool) -> dict[str, float]:
        values = {column: ABSENT_FILL for column in self._all_columns}
        values["struct_n_sites_scored"] = 0.0
        values["struct_present"] = 0.0
        values["struct_unfolded"] = 1.0 if unfolded else 0.0
        return self._select(values)

    def compute(self, instance: Instance) -> dict[str, float]:
        transcript_id = instance.transcript_id
        if not self.lookup.has_transcript(transcript_id):
            # Never folded. Different from "folded, nothing found".
            return self._absent(unfolded=True)

        region = self.utrs.get(transcript_id)
        if not region:
            return self._absent(unfolded=False)

        site_values: list[float] = []
        context_values: dict[int, list[float]] = {
            length: [] for length in self.context_lengths
        }
        for site in classify_seed_sites(
            instance.guide, region, seed_start=self.seed_start, seed_end=self.seed_end
        ):
            # 1-based inclusive already; see site_requests. Must match it exactly, or
            # the lookup misses every key the precompute wrote.
            whole = self.lookup.unpaired(transcript_id, site.end, site.length)
            if whole is not None:
                site_values.append(whole)
            for length in self.context_lengths:
                value = self.lookup.unpaired(transcript_id, site.end, length)
                if value is not None:
                    context_values[length].append(value)

        if not site_values:
            return self._absent(unfolded=False)

        values = {column: ABSENT_FILL for column in self._all_columns}
        values["struct_site_acc_max"] = max(site_values)
        values["struct_site_acc_mean"] = sum(site_values) / len(site_values)
        for length in self.context_lengths:
            found = context_values[length]
            values[f"struct_u{length}_max"] = max(found) if found else ABSENT_FILL
        values["struct_n_sites_scored"] = float(len(site_values))
        values["struct_present"] = 1.0
        values["struct_unfolded"] = 0.0
        return self._select(values)

    def describe(self) -> dict[str, Any]:
        return {
            "family": f"structure/{self.group} (local target accessibility)",
            "group": self.group,
            "seed_window": [self.seed_start, self.seed_end],
            "context_lengths": list(self.context_lengths),
            "aggregation": (
                "max and mean over the seed sites in the 3' UTR; max alone for the "
                "context windows, since the question is whether ANY site is reachable"
            ),
            "absence_policy": (
                "struct_present distinguishes 'sites scored' from 'none'; "
                "struct_unfolded distinguishes 'no site' from 'transcript never folded'"
            ),
            "lookup": self.lookup.describe(),
            "clearance": (
                "values derive from ViennaRNA RNAplfold, which is RESEARCH-ONLY. "
                "Any model fitted on this family inherits that restriction."
            ),
        }


def build_lookup(
    engine,
    guides_by_transcript: Mapping[str, list[str]],
    utrs: Mapping[str, str],
    *,
    seed_start: int = 2,
    seed_end: int = 8,
    context_lengths: tuple[int, ...] = DEFAULT_CONTEXT_LENGTHS,
    progress: Callable[[int, int], None] | None = None,
) -> AccessibilityLookup:
    """Fold each transcript once and keep only the values its guides' sites need.

    Folding is per transcript; the guide only decides *which* positions matter. Keeping
    the full profile for 9,189 UTRs would be hundreds of MB for values almost all of
    which are never read, so the requested positions are collected first and the profile
    is discarded as soon as it has been sampled.
    """
    wanted: dict[str, set[tuple[int, int]]] = {}
    for transcript_id, guides in guides_by_transcript.items():
        region = utrs.get(transcript_id)
        if not region:
            continue
        requests: set[tuple[int, int]] = set()
        for guide in guides:
            requests.update(
                site_requests(
                    guide,
                    region,
                    seed_start=seed_start,
                    seed_end=seed_end,
                    context_lengths=context_lengths,
                )
            )
        if requests:
            wanted[transcript_id] = requests

    lookup = AccessibilityLookup()
    sequences = [(tid, utrs[tid]) for tid in sorted(wanted)]
    total = len(sequences)
    for index, profile in enumerate(engine.profiles(sequences), start=1):
        lookup.add_profile(profile, wanted[profile.transcript_id])
        if progress and (index % 100 == 0 or index == total):
            progress(index, total)
    return lookup

"""Candidate site records and the deterministic candidate table.

One ``CandidateSite`` is one (query strand, transcript, position) candidate, from either
evidence route:

  * ``seed``       - a canonical seed-complement site in a 3' UTR (§3.2).
  * ``near_match`` - a near-perfect match of the full guide over the whole transcript (§3.3).

Mismatch geometry is retained in full rather than collapsed to a count. §10 lists
"treating mismatch *count* as sufficient and discarding position/wobble/bulge detail" as
an anti-pattern, so the detail fields below are not optional extras — they are the point.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Literal, Sequence

from sirna_ot.canonical import write_tsv_atomic
from sirna_ot.nucleic import normalise, reverse_complement

Evidence = Literal["seed", "near_match"]
AssessedStrand = Literal["guide", "passenger"]


@dataclass(frozen=True, slots=True)
class Query:
    """One compound's sequences, as submitted for enumeration.

    ``passenger`` is optional, but its absence is recorded rather than hidden. When it
    is not supplied we fall back to ``reverse_complement(guide)``, which is only an
    approximation: real duplexes carry overhangs and strand-specific chemistry. §3.3
    requires both strands to be assessed, so the fallback is better than skipping the
    passenger strand — but a report must be able to say which it used, hence
    ``passenger_is_derived``.
    """

    query_id: str
    guide: str
    passenger: str | None = None

    def __post_init__(self) -> None:
        object.__setattr__(self, "guide", normalise(self.guide, name="guide"))
        if self.passenger is not None:
            object.__setattr__(
                self, "passenger", normalise(self.passenger, name="passenger")
            )

    @property
    def passenger_is_derived(self) -> bool:
        return self.passenger is None

    @property
    def passenger_sequence(self) -> str:
        return self.passenger if self.passenger is not None else reverse_complement(self.guide)

    def sequence_for(self, strand: str) -> str:
        if strand == "guide":
            return self.guide
        if strand == "passenger":
            return self.passenger_sequence
        raise ValueError(f"unknown strand {strand!r}; expected 'guide' or 'passenger'")


@dataclass(frozen=True, slots=True)
class Mismatch:
    """A non-Watson-Crick column that is not a wobble.

    ``guide_position`` is 1-based in guide 5'->3' coordinates, *not* alignment
    coordinates. Keeping it in guide space is what makes position comparable across
    transcripts and across strands.
    """

    guide_position: int
    guide_base: str
    target_base: str

    def render(self) -> str:
        return f"{self.guide_position}{self.guide_base}>{self.target_base}"


@dataclass(frozen=True, slots=True)
class Wobble:
    """A G:U pair, recorded with the strand that carries the G (§3.3)."""

    guide_position: int
    guide_base: str
    target_base: str
    kind: str  # "G:U" (guide G) or "U:G" (target G)

    def render(self) -> str:
        return f"{self.guide_position}{self.kind}"


@dataclass(frozen=True, slots=True)
class Bulge:
    """An unpaired insertion, recorded by the strand it sits on.

    ``side`` is ``"guide"`` or ``"target"``. Penso-Dolfin et al. (2026) found
    target-side bulges over-represented among real off-targets relative to guide-side
    ones, so collapsing the two would discard discriminating signal.
    """

    guide_position: int
    side: str
    length: int

    def render(self) -> str:
        return f"{self.guide_position}{self.side[0]}+{self.length}"


def _render_list(items: Iterable) -> str:
    rendered = [item.render() for item in items]
    return ";".join(rendered) if rendered else ""


@dataclass(frozen=True, slots=True)
class CandidateSite:
    species: str
    assessed_strand: str
    query_id: str
    transcript_id: str
    gene_id: str
    gene_name: str
    evidence: str
    site_class: str  # seed class, or "near-match" for the alignment route
    region: str  # "3utr" | "transcript"
    region_start: int  # 1-based inclusive, in region coordinates
    region_end: int
    mismatches: tuple[Mismatch, ...] = field(default_factory=tuple)
    wobbles: tuple[Wobble, ...] = field(default_factory=tuple)
    bulges: tuple[Bulge, ...] = field(default_factory=tuple)

    @property
    def n_mismatches(self) -> int:
        return len(self.mismatches)

    @property
    def n_wobbles(self) -> int:
        return len(self.wobbles)

    @property
    def n_bulges(self) -> int:
        return len(self.bulges)

    def as_row(self, columns: Sequence[str]) -> list:
        values = {
            "species": self.species,
            "assessed_strand": self.assessed_strand,
            "query_id": self.query_id,
            "transcript_id": self.transcript_id,
            "gene_id": self.gene_id,
            "gene_name": self.gene_name,
            "evidence": self.evidence,
            "site_class": self.site_class,
            "region": self.region,
            "region_start": self.region_start,
            "region_end": self.region_end,
            "n_mismatches": self.n_mismatches,
            "n_wobbles": self.n_wobbles,
            "n_bulges": self.n_bulges,
            "mismatch_detail": _render_list(self.mismatches),
            "wobble_detail": _render_list(self.wobbles),
            "bulge_detail": _render_list(self.bulges),
        }
        missing = [c for c in columns if c not in values]
        if missing:
            raise KeyError(f"candidate table requests unknown column(s): {missing}")
        return [values[c] for c in columns]


#: Total order for the candidate table. Every field a tie could turn on is included, so
#: the sort is total and the output file hash is stable across runs and platforms.
SORT_KEY_FIELDS = (
    "species",
    "assessed_strand",
    "query_id",
    "transcript_id",
    "region",
    "region_start",
    "region_end",
    "evidence",
    "site_class",
)


def sort_candidates(candidates: Iterable[CandidateSite]) -> list[CandidateSite]:
    """Sort into the canonical total order (§3.3 acceptance: 'stable, sorted')."""

    def key(site: CandidateSite):
        return tuple(
            (getattr(site, name) if name != "site_class" else site.site_class)
            for name in SORT_KEY_FIELDS
        ) + (
            _render_list(site.mismatches),
            _render_list(site.wobbles),
            _render_list(site.bulges),
        )

    return sorted(candidates, key=key)


def write_candidate_table(
    path: Path,
    candidates: Iterable[CandidateSite],
    columns: Sequence[str],
    float_format: str = "%.6g",
) -> str:
    """Write the sorted candidate table. Returns the SHA256 of the bytes written."""
    ordered = sort_candidates(candidates)
    rows = [site.as_row(columns) for site in ordered]
    return write_tsv_atomic(Path(path), rows, columns, float_format)

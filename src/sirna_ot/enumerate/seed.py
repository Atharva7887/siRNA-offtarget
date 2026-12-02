"""Seed extraction and canonical seed-site typing (§3.2).

The seed is guide-strand positions 2-8 (7 nt), read 5'->3'. Seed-complement sites in
3' UTRs are classified by the TargetScan convention, in decreasing order of repression
likelihood: ``8mer`` > ``7mer-m8`` > ``7mer-A1`` > ``6mer``.

Geometry
--------
Let the guide be ``g1 g2 ... gN`` (5'->3'). A site on the target, read 5'->3', is laid
out as::

    5'-[ c(g8) ][  revcomp(g2..g7)  ][ t1 ]-3'
         m8            6mer core       A1

because the target runs antiparallel to the guide: the base pairing with ``g8`` sits at
the 5' end of the site, and the base pairing with ``g1`` sits at the 3' end.

  * ``6mer``     - the 6-nt core alone (pairs g2..g7).
  * ``7mer-m8``  - core plus a match to ``g8`` on its 5' side.
  * ``7mer-A1``  - core plus an ``A`` on its 3' side. Per TargetScan, the A1 position is
    scored as an ``A`` in the *target* regardless of the identity of ``g1``; it reflects
    an Argonaute binding pocket preference, not a base pair.
  * ``8mer``     - both of the above.

Classification is mutually exclusive and hierarchical: each core occurrence yields
exactly one site of the highest class it qualifies for.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterator

from sirna_ot.nucleic import complement, normalise, reverse_complement

# Ordered most- to least-repressive. Order is semantic: it drives the hierarchy.
SEED_SITE_CLASSES: tuple[str, ...] = ("8mer", "7mer-m8", "7mer-A1", "6mer")

#: Nucleotide required at the A1 position of the target for an A1-class site.
A1_BASE = "A"


@dataclass(frozen=True, slots=True)
class SeedSite:
    """One classified seed-complement site in a target region.

    Coordinates are **1-based inclusive** over the region searched (normally a 3' UTR),
    matching the convention used in the candidate table and the report.
    """

    site_class: str
    start: int
    end: int
    motif: str

    @property
    def length(self) -> int:
        return self.end - self.start + 1


def extract_seed(guide: str, start: int = 2, end: int = 8) -> str:
    """Return guide positions ``start..end`` (1-based inclusive), 5'->3', as DNA.

    Raises if the guide is too short — truncating a seed silently would produce
    plausible-looking but wrong site counts.
    """
    seq = normalise(guide, name="guide")
    if start < 1 or end < start:
        raise ValueError(f"invalid seed window {start}..{end}")
    if len(seq) < end:
        raise ValueError(
            f"guide of length {len(seq)} is too short for seed window {start}..{end}"
        )
    return seq[start - 1 : end]


def seed_site_motifs(guide: str, start: int = 2, end: int = 8) -> dict[str, str]:
    """Return the literal target motif for each canonical site class.

    Useful on its own for debugging and for cross-checking against TargetScanTools.
    """
    seed = extract_seed(guide, start, end)
    core = reverse_complement(seed[:-1])  # pairs g(start)..g(end-1)
    m8 = complement(seed[-1])  # pairs g(end)
    return {
        "8mer": m8 + core + A1_BASE,
        "7mer-m8": m8 + core,
        "7mer-A1": core + A1_BASE,
        "6mer": core,
    }


def _find_all(haystack: str, needle: str) -> Iterator[int]:
    """Yield every 0-based start index of ``needle``, including overlaps."""
    if not needle:
        return
    index = haystack.find(needle)
    while index != -1:
        yield index
        index = haystack.find(needle, index + 1)


def classify_seed_sites(
    guide: str,
    region: str,
    *,
    seed_start: int = 2,
    seed_end: int = 8,
    include_classes: tuple[str, ...] | list[str] = SEED_SITE_CLASSES,
) -> list[SeedSite]:
    """Find and classify every canonical seed-complement site in ``region``.

    ``region`` is normally a 3' UTR. Returns sites sorted by start coordinate, then by
    class rank — a total order, so the output is stable.
    """
    unknown = sorted(set(include_classes) - set(SEED_SITE_CLASSES))
    if unknown:
        raise ValueError(
            f"unknown site class(es) {unknown}; supported: {list(SEED_SITE_CLASSES)}"
        )

    seed = extract_seed(guide, seed_start, seed_end)
    core = reverse_complement(seed[:-1])
    m8 = complement(seed[-1])
    core_len = len(core)
    target = normalise(region, name="target region")
    wanted = set(include_classes)

    sites: list[SeedSite] = []
    for idx in _find_all(target, core):
        # Flanks. A core at the very edge of the region simply cannot extend.
        has_m8 = idx > 0 and target[idx - 1] == m8
        has_a1 = (idx + core_len) < len(target) and target[idx + core_len] == A1_BASE

        if has_m8 and has_a1:
            site_class, start0, end0 = "8mer", idx - 1, idx + core_len + 1
        elif has_m8:
            site_class, start0, end0 = "7mer-m8", idx - 1, idx + core_len
        elif has_a1:
            site_class, start0, end0 = "7mer-A1", idx, idx + core_len + 1
        else:
            site_class, start0, end0 = "6mer", idx, idx + core_len

        if site_class not in wanted:
            continue
        sites.append(
            SeedSite(
                site_class=site_class,
                start=start0 + 1,  # to 1-based inclusive
                end=end0,
                motif=target[start0:end0],
            )
        )

    rank = {name: i for i, name in enumerate(SEED_SITE_CLASSES)}
    sites.sort(key=lambda s: (s.start, rank[s.site_class], s.end))
    return sites


def count_sites_by_class(sites: list[SeedSite]) -> dict[str, int]:
    """Counts keyed by class, always including every class (zeros present).

    Explicit zeros matter downstream: the POTS weighted sum (§4.2) must distinguish
    "no sites of this class" from "this class was not assessed".
    """
    counts = {name: 0 for name in SEED_SITE_CLASSES}
    for site in sites:
        counts[site.site_class] += 1
    return counts

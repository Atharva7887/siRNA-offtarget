"""Seed-route enumeration over a **named subset** of transcripts (§3.2).

`enumerate/run.py` drives the full-transcriptome run and writes a candidate table.
Scoring against a labelled dataset needs something narrower: the guides that dataset
measured, against exactly the transcripts whose expression it reported. Running the
whole transcriptome and filtering afterwards would do ~20x the work and, worse, would
invite a silent mismatch between the transcripts scored and the transcripts labelled.

The artefact this produces is deliberately explicit about **which pairs were
enumerated**. A `(guide, transcript)` absent from `counts` means "enumerated, no sites
found"; a transcript absent from `transcripts` means "never enumerated". Those are
different facts, and collapsing them is how a transcript with no 3' UTR ends up scored
as a transcript with no off-target site.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from sirna_ot.enumerate.seed import SEED_SITE_CLASSES, classify_seed_sites


class ReadoutSiteError(ValueError):
    pass


def load_utr_fasta(path: str | Path) -> dict[str, str]:
    """Load `three_prime_utr.fa` as transcript_id -> 3' UTR sequence.

    Keyed on the first `|` field of the header, which is the transcript id as the
    source wrote it -- versioned for RefSeq (`NM_000014.6`), which is what DeepRNAi's
    readout column carries. Stripping the version here would be a silent widening of
    the match.
    """
    path = Path(path)
    if not path.exists():
        raise ReadoutSiteError(
            f"missing 3' UTR FASTA at {path}. Run `sirna-ot extract --species <name>` "
            "first."
        )
    utrs: dict[str, str] = {}
    transcript_id: str | None = None
    chunks: list[str] = []
    with open(path, "r", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">"):
                if transcript_id is not None:
                    utrs[transcript_id] = "".join(chunks)
                transcript_id = line[1:].split("|", 1)[0].strip()
                chunks = []
            else:
                chunks.append(line.strip())
    if transcript_id is not None:
        utrs[transcript_id] = "".join(chunks)
    return utrs


@dataclass(frozen=True)
class ReadoutSites:
    """Seed sites for a set of guides over a set of transcripts.

    `counts` holds only pairs with at least one site. `transcripts` is the full set that
    was searched, so a caller can tell a genuine zero from an absence.
    """

    #: guide (upper, DNA) -> transcript_id -> {site class: count}
    counts: Mapping[str, Mapping[str, Mapping[str, int]]]
    #: Every transcript searched, in sorted order.
    transcripts: tuple[str, ...]
    #: Every guide searched, in sorted order.
    guides: tuple[str, ...]
    #: Transcripts a caller asked for that had no 3' UTR available.
    missing_transcripts: tuple[str, ...] = ()
    seed_start: int = 2
    seed_end: int = 8
    site_classes: tuple[str, ...] = SEED_SITE_CLASSES
    provenance: str = "sirna_ot.enumerate.seed (ours, Phase 1)"

    def for_pair(self, guide: str, transcript_id: str) -> dict[str, int] | None:
        """Counts for one pair, or `None` when the pair was never enumerated.

        Returns explicit zeros for an enumerated pair with no sites: the POTS weighted
        sum needs "no sites of this class" to be distinguishable from "this class was
        not assessed" (§4.2).
        """
        key = guide.upper()
        if key not in self.counts or transcript_id not in set(self.transcripts):
            return None
        found = self.counts[key].get(transcript_id, {})
        return {name: int(found.get(name, 0)) for name in self.site_classes}

    def describe(self) -> dict[str, Any]:
        pairs_with_sites = sum(len(v) for v in self.counts.values())
        return {
            "guides": len(self.guides),
            "transcripts": len(self.transcripts),
            "pairs_enumerated": len(self.guides) * len(self.transcripts),
            "pairs_with_at_least_one_site": pairs_with_sites,
            "missing_transcripts": len(self.missing_transcripts),
            "seed_window": [self.seed_start, self.seed_end],
            "site_classes": list(self.site_classes),
            "provenance": self.provenance,
        }


def enumerate_readout_sites(
    guides: Iterable[str],
    utrs: Mapping[str, str],
    *,
    transcripts: Sequence[str] | None = None,
    seed_start: int = 2,
    seed_end: int = 8,
    site_classes: Sequence[str] = SEED_SITE_CLASSES,
) -> ReadoutSites:
    """Classify canonical seed sites for every (guide, transcript) pair.

    `transcripts` restricts the search to the transcripts a dataset actually measured;
    those without a 3' UTR are reported in `missing_transcripts` rather than searched
    and silently scored as clean.
    """
    wanted = sorted(set(transcripts)) if transcripts is not None else sorted(utrs)
    searched = [t for t in wanted if utrs.get(t)]
    missing = [t for t in wanted if not utrs.get(t)]
    guide_list = sorted({g.strip().upper() for g in guides if g and g.strip()})
    if not guide_list:
        raise ReadoutSiteError("no guides supplied")
    if not searched:
        raise ReadoutSiteError(
            "no transcript in the requested set has a 3' UTR to search"
        )

    classes = tuple(site_classes)
    counts: dict[str, dict[str, dict[str, int]]] = {}
    for guide in guide_list:
        per_transcript: dict[str, dict[str, int]] = {}
        for transcript_id in searched:
            sites = classify_seed_sites(
                guide,
                utrs[transcript_id],
                seed_start=seed_start,
                seed_end=seed_end,
                include_classes=classes,
            )
            if not sites:
                continue
            tally: dict[str, int] = {}
            for site in sites:
                tally[site.site_class] = tally.get(site.site_class, 0) + 1
            per_transcript[transcript_id] = tally
        counts[guide] = per_transcript

    return ReadoutSites(
        counts=counts,
        transcripts=tuple(searched),
        guides=tuple(guide_list),
        missing_transcripts=tuple(missing),
        seed_start=seed_start,
        seed_end=seed_end,
        site_classes=classes,
    )
